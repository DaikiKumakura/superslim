"""Regression tests for the documented SuperSLIM export check command."""

from contextlib import nullcontext
from pathlib import Path
import runpy
import sys
from types import SimpleNamespace

import numpy as np
import pytest

EXPORT = Path(__file__).resolve().parents[1] / 'training' / 'src' / 'export.py'


@pytest.mark.parametrize(('drift', 'unstable', 'status'), [
    (False, False, 0),
    (True, False, 1),
    (False, True, 1),
])
def test_export_check_cli_status(monkeypatch, tmp_path, drift, unstable, status):
    reports = {}
    loads = []

    class Model:
        def __init__(self, value):
            self.value = value

        def genes(self):
            return range(2000)

        def predict(self, genes, system):
            return SimpleNamespace(values=np.full((len(genes), 1), self.value))

    def load(path):
        loads.append(path)
        return Model(float((drift and len(loads) != 2) or (unstable and len(loads) == 3)))

    modules = {
        'torch': SimpleNamespace(),
        'pipeline': SimpleNamespace(),
        'export_utils': SimpleNamespace(),
        'threadpoolctl': SimpleNamespace(threadpool_limits=lambda **kw: nullcontext()),
        'evaluate': SimpleNamespace(OUT=tmp_path, RES=tmp_path, PREDICTED=['k562_gwps']),
        'common': SimpleNamespace(
            read=lambda path: {'adopt': False, 'c0_hyper': {}},
            atomic_json=lambda path, data: reports.update({path.name: data}),
        ),
        'superslim': SimpleNamespace(SuperSLIM=SimpleNamespace(load=load)),
    }
    for name, module in modules.items():
        monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.setattr(sys, 'argv', [str(EXPORT), 'check', 'baseline.npz'])

    with pytest.raises(SystemExit) as exc:
        runpy.run_path(str(EXPORT), run_name='__main__')
    assert exc.value.code == status

    report = reports['check_vs_open_v4.json']
    assert report['k562_gwps']['pass'] is not drift
    assert report['P4_determinism'] is not unstable
