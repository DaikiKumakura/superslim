"""SuperSLIM inference (NumPy only).

SuperSLIM is a compact descendant of SLIM (Rasmussen Lab, MIT licence); it is an independent project and is not affiliated with the SLIM authors.

A SuperSLIM model file (``.npz``) holds, for each *learned system* (a cell line or condition), a small head that predicts the mean transcriptome response to knocking
down a gene: ``prediction = base + scale * (latent @ basis)``. The latent vector is predicted from the gene's catalog features (4-bit table) and from the responses of the
same gene in other systems; the head is a ridge-linear map mixed with a small INT8 MLP. Output unit: change of the mean expression versus control cells (log1p counts per
10,000 for most systems). A prediction is only meaningful for the systems in the model file; there is no transfer to unseen cell lines.
"""
from __future__ import annotations

import hashlib
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np

from .calibration import HIT_K, TABLES

CTRL_SCALE = 1.0 / 4096.0


def _names(blob: np.ndarray) -> np.ndarray:
    return np.array(bytes(blob).decode().split("\n"))


def _unpack_q4(packed: np.ndarray, scale: np.ndarray, shape) -> np.ndarray:
    hi = (packed >> 4).astype(np.int16) - 8
    lo = (packed & 15).astype(np.int16) - 8
    q = np.empty(packed.size * 2, np.int16)
    q[0::2] = hi
    q[1::2] = lo
    return q.reshape(shape).astype(np.float32) * scale.astype(np.float32)


@dataclass
class Prediction:
    """Predicted responses. ``values[i, j]`` is the change of gene ``output_genes[j]`` when ``genes[i]`` is perturbed."""

    line: str
    genes: List[str]
    output_genes: np.ndarray
    values: np.ndarray

    def to_dict(self) -> Dict[str, np.ndarray]:
        return {g: self.values[i] for i, g in enumerate(self.genes)}

    def top(self, gene: str, n: int = 20, direction: str = "down") -> List[tuple]:
        """The ``n`` output genes with the strongest predicted decrease (``direction='down'``) or increase (``'up'``) for ``gene``."""
        v = self.values[self.genes.index(gene)]
        order = np.argsort(v) if direction == "down" else np.argsort(-v)
        return [(str(self.output_genes[j]), float(v[j])) for j in order[:n]]


@dataclass
class Screen:
    """Strongest predicted changes for many perturbed genes: ``hits[i, k]`` is the output gene ranked ``k + 1`` for ``genes[i]``, ``values[i, k]`` its change."""

    line: str
    direction: str
    genes: List[str]
    hits: np.ndarray
    values: np.ndarray

    def rows(self) -> List[tuple]:
        """Long format: one ``(gene, rank, output_gene, change)`` per hit."""
        return [(g, k + 1, str(self.hits[i, k]), float(self.values[i, k])) for i, g in enumerate(self.genes) for k in range(self.hits.shape[1])]


@dataclass
class Ranking:
    """Candidate perturbations ranked by the correlation of their predicted response with a signature (see ``SuperSLIM.reverse``).

    ``hit_rates[i]`` (released models, default options only; otherwise ``None``) is how often, in validation, the true knockdown ranked
    within the top ``i + 1`` when its response measured in another cell type was the signature (NaN beyond rank 1000). ``note`` repeats
    the warning given for systems where these rates are experimental or barely better than chance."""

    line: str
    mode: str
    n_signature_genes: int
    genes: List[str]
    scores: np.ndarray
    hit_rates: Optional[np.ndarray] = None
    note: Optional[str] = None

    def top(self, n: int = 20) -> List[tuple]:
        return [(g, float(v)) for g, v in zip(self.genes[:n], self.scores[:n])]


def _top_k(V: np.ndarray, n: int, direction: str) -> np.ndarray:
    """Column indices of the ``n`` smallest (``down``) or largest (``up``) values of each row, in order; equal values keep the lower index first."""
    S = V if direction == "down" else -V
    n = min(n, S.shape[1])
    part = np.argpartition(S, n - 1, axis=1)[:, :n] if n < S.shape[1] else np.tile(np.arange(S.shape[1]), (len(S), 1))
    vals = np.take_along_axis(S, part, 1)
    order = np.lexsort((part, vals), axis=1)
    return np.take_along_axis(part, order, 1)


class SuperSLIM:
    def __init__(self, arrays: Dict[str, np.ndarray]):
        z = self.z = dict(arrays)
        if "format" not in z or not str(z["format"]).startswith("superslim-open"):
            raise ValueError("Not a SuperSLIM model file (expected format 'superslim-open-v*').")
        self.catalog = _names(z["catalog_b"])
        self._lookup = {g: i for i, g in enumerate(self.catalog)}
        self._X = _unpack_q4(z["x_q4"], z["x_scale4"], (len(self.catalog), int(z["x_dim"])))
        self._systems = [str(x) for x in _names(z["systems_b"])]
        self._sources = [str(x) for x in _names(z["sources_b"])]
        self._out: Dict[str, tuple] = {}
        for n in self._systems:
            lg = _names(z[f"sys/{n}/genes_b"])
            self._out[n] = (lg, {g: i for i, g in enumerate(lg)})
        self.sha256: Optional[str] = None  # set by load(); selects the hit-rate table of a released model
        self._cx: Dict[str, tuple] = {}
        self._heads: Dict[str, dict] = {}  # dequantized arrays of a system, built on its first use and reused

    def _source(self, n: str) -> tuple:
        if n not in self._cx:
            z = self.z
            idx = z[f"cx/{n}/idx"].astype(int)
            self._cx[n] = ({int(g): i for i, g in enumerate(idx)}, z[f"cx/{n}/codes"].astype(np.float32) * float(z[f"cx/{n}/scale"]) / z[f"cx/{n}/std"])
        return self._cx[n]

    def _head(self, line: str) -> dict:
        h = self._heads.get(line)
        if h is None:
            z = self.z
            p, q = f"sys/{line}/", f"sys/{line}_"
            nets = [[(z[f"{q}mlp{s}_w{layer}"].astype(np.float32) * z[f"{q}mlp{s}_s{layer}"][:, None], z[f"{q}mlp{s}_b{layer}"].astype(np.float32)) for layer in range(3)]
                    for s in range(int(z[q + "mlp_n"]))]
            h = {"sources": [str(x) for x in _names(z[p + "sources_b"])], "x_mean": z[p + "x_mean"], "x_sd": z[p + "x_sd"], "x_scale": z[p + "x_scale"], "W": z[p + "W"],
                 "alpha": float(z[p + "alpha"]), "nets": nets, "B": z[p + "basis_q"].astype(np.float32) * z[p + "basis_scale"][:, None], "base": z[p + "base16"].astype(np.float32),
                 "s": float(z[p + "s"]), "ctrl": z[p + "control16"].astype(np.float32) * np.float32(CTRL_SCALE) if bool(z[p + "has_control"]) else None, "own": float(z[p + "own_value"])}
            self._heads[line] = h
        return h

    # ------------------------------------------------------------------ loading / introspection
    @classmethod
    def load(cls, path: "str | Path") -> "SuperSLIM":
        with np.load(str(path), allow_pickle=False) as f:
            m = cls({k: f[k] for k in f.files})
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
        m.sha256 = h.hexdigest()
        return m

    @property
    def lines(self) -> List[str]:
        """Learned systems available in this file."""
        return list(self._systems)

    def genes(self) -> List[str]:
        """Input genes (catalog) that can be perturbed."""
        return [str(g) for g in self.catalog]

    def supports(self, gene: str) -> bool:
        return gene in self._lookup

    def output_genes(self, line: str) -> np.ndarray:
        self._check_line(line)
        return self._out[line][0]

    def info(self) -> Dict[str, object]:
        """Summary of the loaded model: systems, number of input genes, number of output genes per system."""
        return {"systems": self.lines, "n_input_genes": int(len(self.catalog)), "n_output_genes": {L: int(len(self.output_genes(L))) for L in self.lines}}

    def __repr__(self) -> str:
        return f"SuperSLIM(systems={self.lines}, input_genes={len(self.catalog)})"

    def _check_line(self, line: str) -> None:
        if line not in self._out:
            raise ValueError(f"Unknown system '{line}'. Available: {', '.join(self.lines)}")

    # ------------------------------------------------------------------ prediction
    def _x(self, names: Sequence[str]) -> np.ndarray:
        miss = [g for g in names if g not in self._lookup]
        if miss:
            raise ValueError("Unsupported input gene (no feature row): " + ", ".join(miss[:5]))
        return self._X[[self._lookup[g] for g in names]]

    @staticmethod
    def _mlp(nets: list, Xs: np.ndarray) -> np.ndarray:
        outs = []
        for net in nets:
            x = Xs.astype(np.float32)
            for layer, (W, b) in enumerate(net):
                x = x @ W.T + b
                if layer < 2:
                    x = np.maximum(x, 0)
            outs.append(x)
        return np.mean(outs, axis=0)

    def _background(self, line: str) -> np.ndarray:
        """The average predicted response over every input gene, computed in the latent space (base + s * mean latent @ basis; no floor)."""
        h = self._head(line)
        if "background" not in h:
            names = self.genes()
            Zs = [self._latent(names[i:i + 2000], line) for i in range(0, len(names), 2000)]
            mz = np.concatenate(Zs).astype(np.float64).mean(0)
            h["background"] = h["base"].astype(np.float64) + h["s"] * (mz @ h["B"].astype(np.float64))
        return h["background"]

    def _latent(self, names: List[str], line: str) -> np.ndarray:
        h = self._head(line)
        F = [self._x(names)]
        for s in h["sources"]:
            lookup, codes = self._source(s)
            C = np.zeros((len(names), codes.shape[1]), np.float32)
            av = np.zeros((len(names), 1), np.float32)
            for i, g in enumerate(names):
                j = lookup.get(self._lookup[g])
                if j is not None:
                    C[i] = codes[j]
                    av[i, 0] = 1.0
            F += [C, av]
        F = np.column_stack(F).astype(np.float32)
        Xs = (F - h["x_mean"]) / h["x_sd"] * h["x_scale"]
        a = h["alpha"]
        return (1 - a) * (Xs @ h["W"]) + a * self._mlp(h["nets"], Xs)

    def _raw(self, names: List[str], line: str, cols: Optional[np.ndarray] = None) -> np.ndarray:
        """Predicted changes of the output genes ``cols`` (all if None) for the input genes ``names``."""
        h = self._head(line)
        Z = self._latent(names, line)
        if cols is None:
            B, base, ctrl = h["B"], h["base"], h["ctrl"]
        else:
            B, base, ctrl = h["B"][:, cols], h["base"][cols], (None if h["ctrl"] is None else h["ctrl"][cols])
        raw = (base + h["s"] * (Z @ B)).astype(np.float32)
        if ctrl is not None:  # expression (control + change) cannot go below zero
            raw = np.maximum(raw + ctrl, 0) - ctrl
        lg, gpos = self._out[line]
        colpos = gpos if cols is None else {str(lg[c]): k for k, c in enumerate(cols)}
        for i, g in enumerate(names):  # the perturbed gene itself is set to a constant
            j = colpos.get(g)
            if j is not None:
                raw[i, j] = h["own"]
        return raw

    def predict(self, genes: Iterable[str], line: str) -> Prediction:
        """Predict the response of ``line`` to perturbing each gene in ``genes``."""
        names = list(genes)
        self._check_line(line)
        return Prediction(line, names, self._out[line][0], self._raw(names, line))

    def _columns(self, line: str, output_genes: Sequence[str]) -> np.ndarray:
        gpos = self._out[line][1]
        miss = [g for g in output_genes if g not in gpos]
        if miss:
            raise ValueError(f"Not an output gene of '{line}': " + ", ".join(miss[:5]))
        return np.array([gpos[g] for g in output_genes], int)

    def _chunks(self, genes: Optional[Iterable[str]], chunk: int):
        names = self.genes() if genes is None else list(genes)
        self._x(names)  # check every gene before any work
        for i in range(0, len(names), chunk):
            yield names[i:i + chunk]

    def screen(self, line: str, genes: Optional[Iterable[str]] = None, n: int = 20, direction: str = "down",
               output_genes: Optional[Sequence[str]] = None, include_self: bool = False, chunk: int = 1000):
        """Predict many perturbations (default: every input gene) in chunks and keep only what is needed.

        Without ``output_genes``: the ``n`` strongest decreases (``direction='down'``) or increases (``'up'``) for each perturbed gene, as a
        :class:`Screen`; the perturbed gene itself is left out unless ``include_self``. With ``output_genes``: a :class:`Prediction` restricted to
        those output genes. Memory grows with ``chunk`` times the number of output genes, not with the number of perturbed genes."""
        self._check_line(line)
        if direction not in ("down", "up"):
            raise ValueError("direction must be 'down' or 'up'")
        lg, gpos = self._out[line]
        if output_genes is not None:
            cols = self._columns(line, list(output_genes))
            parts, names = [], []
            for part in self._chunks(genes, chunk):
                parts.append(self._raw(part, line, cols))
                names += part
            return Prediction(line, names, lg[cols], np.vstack(parts) if parts else np.zeros((0, len(cols)), np.float32))
        hits, vals, names = [], [], []
        k = max(0, min(n, len(lg) - (0 if include_self else 1)))
        for part in self._chunks(genes, chunk):
            V = self._raw(part, line)
            if not include_self:
                for i, g in enumerate(part):
                    j = gpos.get(g)
                    if j is not None:
                        V[i, j] = np.inf if direction == "down" else -np.inf
            idx = _top_k(V, k, direction)
            hits.append(lg[idx])
            vals.append(np.take_along_axis(V, idx, 1))
            names += part
        return Screen(line, direction, names, np.vstack(hits) if hits else np.zeros((0, k), lg.dtype), np.vstack(vals) if vals else np.zeros((0, k), np.float32))

    def reverse(self, signature: Dict[str, float], line: str, genes: Optional[Iterable[str]] = None, mode: str = "reverse",
                specific: bool = True, min_genes: int = 10, chunk: int = 1000) -> Ranking:
        """Rank perturbations by how strongly their predicted response opposes (``mode='reverse'``) or matches (``'mimic'``) a signature.

        ``signature`` maps output genes to a change (for example a disease-versus-healthy log fold change). A candidate's score is the Pearson
        correlation between its predicted changes and the signature, over the signature genes that are output genes of ``line`` (the candidate's
        own gene is left out). With ``specific`` (default) the background, the average predicted response over every input gene of ``line``, is
        subtracted from each prediction first, so that the score reflects what is specific to a perturbation rather than the response shared by
        most knockdowns (predicted responses are strongly correlated across perturbations). ``reverse`` lists the most negative scores first, ``mimic`` the most positive. The ranking generates
        hypotheses; reversing a signature is not evidence of a therapeutic effect.

        For a released model loaded from its file, with all input genes as candidates and ``specific=True``, the result carries ``hit_rates``: in
        validation, the fraction of held-out knockdowns that ranked within the top ``k`` when their response measured in another cell type was
        the signature (interpolated between k = 1, 5, 10, 20, 50, 100, 200, 500, 1000). Signatures from disease or drug studies are further from
        a knockdown, so expect lower rates. A warning is given for systems where the rates are experimental or barely better than chance."""
        self._check_line(line)
        if mode not in ("reverse", "mimic"):
            raise ValueError("mode must be 'reverse' or 'mimic'")
        gpos = self._out[line][1]
        sig = [(g, float(v)) for g, v in signature.items() if g in gpos and np.isfinite(v)]
        if len(sig) < min_genes:
            raise ValueError(f"Only {len(sig)} signature genes are output genes of '{line}' (need at least {min_genes}).")
        sg = [g for g, _ in sig]
        cols = np.array([gpos[g] for g in sg], int)
        y = np.array([v for _, v in sig], np.float64)
        spos = {g: k for k, g in enumerate(sg)}
        names, scores = [], []
        for part in self._chunks(genes, chunk):
            P = self._raw(part, line, cols).astype(np.float64)
            if specific:
                P = P - self._background(line)[cols]
            M = np.ones(P.shape, bool)
            for i, g in enumerate(part):
                j = spos.get(g)
                if j is not None:
                    M[i, j] = False
            cnt = M.sum(1)
            a = np.where(M, P - (np.where(M, P, 0).sum(1) / cnt)[:, None], 0)
            b = np.where(M, y[None, :] - (np.where(M, y[None, :], 0).sum(1) / cnt)[:, None], 0)
            den = np.sqrt((a * a).sum(1) * (b * b).sum(1))
            scores.append(np.where(den > 1e-12, (a * b).sum(1) / np.maximum(den, 1e-300), 0.0))
            names += part
        sc = np.concatenate(scores) if scores else np.zeros(0)
        order = np.argsort(sc if mode == "reverse" else -sc, kind="stable")
        hits, note = None, None
        entry = TABLES.get(self.sha256 or "", {}).get(line)
        if entry is not None:
            if genes is None and specific:
                hits = np.interp(np.arange(1, len(order) + 1), HIT_K, entry["main"], right=np.nan)
            msgs = []
            if entry["status"] == "experimental":
                msgs.append(f"Hit rates for '{line}' are experimental: in validation, the table overestimated how often the true knockdown ranks near the top.")
            if entry["low"]:
                msgs.append(f"In '{line}', a signature measured in another cell type is barely better than chance at ranking the true knockdown near the top; "
                            "signatures measured in the same cell type work much better.")
            if msgs:
                note = " ".join(msgs)
                warnings.warn(note, UserWarning, stacklevel=2)
        return Ranking(line, mode, len(sg), [names[i] for i in order], sc[order], hits, note)

    def compare(self, gene: str, lines: Optional[Sequence[str]] = None) -> Dict[str, Prediction]:
        """The same gene's predicted response in several systems (each in its own output genes and units)."""
        return {L: self.predict([gene], L) for L in (lines or self.lines)}
