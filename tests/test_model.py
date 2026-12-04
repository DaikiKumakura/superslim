"""Tests on a tiny synthetic model file (no real model needed)."""
import numpy as np
import pytest

from superslim import SuperSLIM
from superslim.cli import main as cli_main

N_CAT, DX, K, H, NO, NCODE = 20, 6, 3, 5, 9, 4
GOLD_SUM = 19.530868530273438


def _blob(names):
    return np.frombuffer("\n".join(names).encode(), np.uint8).copy()


def _pack_q4(X):
    sc = np.maximum(np.abs(X).max(0) / 7, 1e-8).astype(np.float32)
    q = (np.clip(np.rint(X / sc), -7, 7).astype(np.int16) + 8).astype(np.uint8).ravel()
    return ((q[0::2] << 4) | q[1::2]).astype(np.uint8), sc


def make_open(seed=0):
    rng = np.random.default_rng(seed)
    cat = [f"G{i}" for i in range(N_CAT)]
    packed, sc = _pack_q4(rng.normal(size=(N_CAT, DX)).astype(np.float32))
    z = {"format": np.array("superslim-open-v1"), "catalog_b": _blob(cat), "x_q4": packed, "x_scale4": sc, "x_dim": np.int32(DX), "systems_b": _blob(["sysa"]), "sources_b": _blob(["sysa", "sysb"])}
    for n in ("sysa", "sysb"):
        z[f"cx/{n}/idx"] = rng.choice(N_CAT, 12, replace=False).astype(np.int32)
        z[f"cx/{n}/codes"] = rng.integers(-100, 100, (12, NCODE)).astype(np.int8)
        z[f"cx/{n}/scale"] = np.float32(0.01)
        z[f"cx/{n}/std"] = np.ones(NCODE, np.float32)
    d = DX + 1 * (NCODE + 1)  # one source: sysb
    p = "sys/sysa/"
    out = [f"O{i}" for i in range(NO - 2)] + ["G1", "G2"]
    z.update({p + "genes_b": _blob(out), p + "basis_q": rng.integers(-50, 50, (K, NO)).astype(np.int8), p + "basis_scale": np.full(K, 0.01, np.float32), p + "base16": (rng.normal(size=NO) * 0.01).astype(np.float16),
              p + "W": rng.normal(size=(d, K)).astype(np.float32) * 0.1, p + "x_mean": np.zeros(d, np.float32), p + "x_sd": np.ones(d, np.float32), p + "x_scale": np.ones(d, np.float32), p + "s": np.float32(1.5), p + "alpha": np.float32(0.25),
              p + "own_value": np.float32(-0.3), p + "has_control": np.array(True), p + "control16": np.rint(np.abs(rng.normal(size=NO)) * 0.2 * 4096).astype(np.int16), p + "sources_b": _blob(["sysb"]), "sys/sysa_mlp_n": np.int32(1)})
    for layer, (o, i) in enumerate([(H, d), (H, H), (K, H)]):
        z[f"sys/sysa_mlp0_w{layer}"] = rng.integers(-50, 50, (o, i)).astype(np.int8)
        z[f"sys/sysa_mlp0_s{layer}"] = np.full(o, 0.01, np.float32)
        z[f"sys/sysa_mlp0_b{layer}"] = np.zeros(o, np.float32)
    return z


def test_open_model_basics():
    m = SuperSLIM(make_open())
    assert m.lines == ["sysa"] and all(type(x) is str for x in m.lines) and "np.str_" not in repr(m) and len(m.genes()) == N_CAT
    r = m.predict(["G0", "G1", "G5"], "sysa")
    assert r.values.shape == (3, NO) and np.isfinite(r.values).all()
    assert np.array_equal(r.values, m.predict(["G0", "G1", "G5"], "sysa").values)


def test_open_model_floor_and_own_gene():
    m = SuperSLIM(make_open())
    r = m.predict([f"G{i}" for i in range(N_CAT)], "sysa")
    ctrl = m.z["sys/sysa/control16"].astype(np.float32) / 4096
    j = list(r.output_genes).index("G1")
    mask = np.ones(NO, bool)
    mask[[list(r.output_genes).index("G1"), list(r.output_genes).index("G2")]] = False
    assert (r.values[:, mask] + ctrl[mask] >= -1e-6).all()
    assert r.values[1, j] == pytest.approx(-0.3)


def test_open_model_unknown_system_and_gene():
    m = SuperSLIM(make_open())
    with pytest.raises(ValueError):
        m.predict(["G0"], "nope")
    with pytest.raises(ValueError):
        m.predict(["X_unknown"], "sysa")


def test_info_repr_and_golden_values():
    m = SuperSLIM(make_open())
    info = m.info()
    assert info["systems"] == ["sysa"] and info["n_input_genes"] == N_CAT and info["n_output_genes"]["sysa"] == NO
    r = m.predict([f"G{i}" for i in range(N_CAT)], "sysa")
    # fixed expected values (float32 arithmetic) guard against numerical drift across platforms and NumPy versions
    assert float(np.abs(r.values).sum()) == pytest.approx(GOLD_SUM, rel=1e-4)


def test_cli(tmp_path, capsys):
    path = tmp_path / "m.npz"
    np.savez(path, **make_open())
    assert cli_main(["info", "--model", str(path)]) == 0
    assert "systems: ['sysa']" in capsys.readouterr().out
    out = tmp_path / "o.csv"
    assert cli_main(["predict", "--model", str(path), "--line", "sysa", "--gene", "G0", "--gene", "G1", "--out", str(out)]) == 0
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "output_gene,G0,G1" and len(lines) == NO + 1
    sc = tmp_path / "s.csv"
    assert cli_main(["screen", "--model", str(path), "--line", "sysa", "--n", "3", "--out", str(sc)]) == 0
    rows = sc.read_text(encoding="utf-8").splitlines()
    assert rows[0] == "input_gene,rank,output_gene,change" and len(rows) == 1 + N_CAT * 3
    sig = tmp_path / "sig.csv"
    names = [f"O{i}" for i in range(NO - 2)] + ["G1", "G2"]
    sig.write_text("\n".join(["gene,change"] + [f"{g},{v}" for g, v in zip(names, np.linspace(-1, 1, NO))]), encoding="utf-8")
    rv = tmp_path / "r.csv"
    assert cli_main(["reverse", "--model", str(path), "--line", "sysa", "--signature", str(sig), "--min-genes", "5", "--out", str(rv)]) == 0
    assert len(rv.read_text(encoding="utf-8").splitlines()) == 1 + N_CAT
    with pytest.raises(SystemExit) as e:
        cli_main(["--version"])
    assert e.value.code == 0
    assert "superslim" in capsys.readouterr().out


def test_rejects_other_files():
    with pytest.raises(ValueError):
        SuperSLIM({"catalog_b": _blob(["A"])})


def test_screen_top_k_and_output_genes():
    m = SuperSLIM(make_open())
    genes = [f"G{i}" for i in range(N_CAT)]
    P = m.predict(genes, "sysa").values
    lg = m.output_genes("sysa")
    for direction, key in (("down", 1), ("up", -1)):
        s = m.screen("sysa", n=4, direction=direction, include_self=True, chunk=7)
        assert s.genes == genes and s.hits.shape == (N_CAT, 4)
        for i in range(N_CAT):
            o = np.argsort(key * P[i], kind="stable")[:4]
            # chunked and full predictions can differ in the last float32 bit with some BLAS builds (seen on macOS)
            assert list(s.hits[i]) == list(lg[o]) and np.allclose(s.values[i], P[i][o], rtol=0, atol=1e-6)
    s = m.screen("sysa", n=NO)  # own gene left out by default
    assert "G1" not in set(s.hits[1]) and "G2" not in set(s.hits[2])
    assert s.hits.shape == (N_CAT, NO - 1) and len(s.rows()) == N_CAT * (NO - 1) and s.rows()[0][:2] == ("G0", 1)
    sub = m.screen("sysa", ["G3", "G1"], output_genes=["G1", "O0"], chunk=1)
    assert sub.values.shape == (2, 2) and sub.values[1, 0] == pytest.approx(-0.3)
    assert np.allclose(sub.values, P[[3, 1]][:, [list(lg).index("G1"), list(lg).index("O0")]], atol=1e-6)
    with pytest.raises(ValueError):
        m.screen("sysa", output_genes=["NOPE"])


def test_reverse_is_a_correlation_ranking():
    m = SuperSLIM(make_open())
    lg = [str(g) for g in m.output_genes("sysa")]
    rng = np.random.default_rng(3)
    sig = {g: float(v) for g, v in zip(lg, rng.normal(size=len(lg)))}
    genes = [f"G{i}" for i in range(N_CAT)]
    P = m.predict(genes, "sysa").values.astype(np.float64)
    bg = m._background("sysa")
    for specific in (False, True):
        r = m.reverse(sig, "sysa", specific=specific, min_genes=5, chunk=6)
        assert r.n_signature_genes == NO and sorted(r.genes) == sorted(genes)
        assert all(np.diff(r.scores) >= 0)
        y = np.array([sig[g] for g in lg])
        for g, sc in zip(r.genes, r.scores):
            row = P[genes.index(g)] - (bg if specific else 0)
            keep = np.array([o != g for o in lg])
            assert sc == pytest.approx(np.corrcoef(row[keep], y[keep])[0, 1], abs=1e-6)  # float32 predictions, BLAS-dependent rounding
    mm = m.reverse(sig, "sysa", mode="mimic", min_genes=5)
    assert all(np.diff(mm.scores) <= 0)
    with pytest.raises(ValueError):
        m.reverse({"O0": 1.0}, "sysa")


def test_reverse_hit_rates_and_warnings(monkeypatch):
    import warnings
    from pathlib import Path

    import superslim.model as sm
    m = SuperSLIM(make_open())
    lg = [str(g) for g in m.output_genes("sysa")]
    sig = {g: float(v) for g, v in zip(lg, np.random.default_rng(5).normal(size=len(lg)))}
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # an unknown model (no file hash) gives no hit rates and no warning
        r = m.reverse(sig, "sysa", min_genes=5)
    assert r.hit_rates is None and r.note is None
    main = (0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
    monkeypatch.setitem(sm.TABLES, "test-sha", {"sysa": {"status": "experimental", "low": True, "main": main, "upper": main}})
    m.sha256 = "test-sha"
    with pytest.warns(UserWarning, match="experimental") as rec:
        r = m.reverse(sig, "sysa", min_genes=5)
    assert "barely better than chance" in str(rec[0].message) and r.note == str(rec[0].message)
    assert len(r.hit_rates) == N_CAT and r.hit_rates[0] == pytest.approx(0.01) and r.hit_rates[2] == pytest.approx(0.03)  # rank 3: halfway from k=1 to k=5
    assert r.hit_rates[9] == pytest.approx(0.1) and all(np.diff(r.hit_rates) >= 0)
    with pytest.warns(UserWarning):
        assert m.reverse(sig, "sysa", genes=["G0", "G1", "G2"], min_genes=5).hit_rates is None  # other candidate sets: no rates
    with pytest.warns(UserWarning):
        assert m.reverse(sig, "sysa", specific=False, min_genes=5).hit_rates is None
    path = Path(__file__).resolve().parents[1] / "r" / "R" / "calibration.R"
    if path.exists():  # the R package must ship the same table
        import re
        txt = path.read_text(encoding="utf-8")
        for sha, systems in sm.TABLES.items():
            if sha == "test-sha":
                continue
            assert sha in txt
            for line, e in systems.items():
                row = re.search(rf"\n    {line} = list\(status = \"(\w+)\", low = (TRUE|FALSE), main = c\(([^)]*)\), upper = c\(([^)]*)\)\)", txt)
                assert row and row.group(1) == e["status"] and (row.group(2) == "TRUE") == e["low"]
                assert [float(x) for x in row.group(3).split(",")] == list(e["main"]) and [float(x) for x in row.group(4).split(",")] == list(e["upper"])


def test_load_sets_file_hash(tmp_path):
    import hashlib
    path = tmp_path / "m.npz"
    np.savez(path, **make_open())
    assert SuperSLIM.load(path).sha256 == hashlib.sha256(path.read_bytes()).hexdigest()
