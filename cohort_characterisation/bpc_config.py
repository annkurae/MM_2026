# -*- coding: utf-8 -*-
"""Cohort selection rule + output paths, shared by every bpc_* step.

    --gate Malignant --min-cells 50    malignant-gate pseudobulk, >= 50 cells   (default)
    --gate all       --min-cells 100   every cell of the sample, any population, >= 100
    --gate <Population> ...            cells of one annotated population (cell object)

`Malignant` (or any other pseudobulk gate name) is counted from the pseudobulk
object, exactly as the FCRL2 reports and the first version of this report did.
`all` and other population names are counted from the annotated PC + TME cell
object, because the pseudobulk has no "all cells" row. The two sources are not
interchangeable for Malignant: their per-sample malignant counts differ
(231 vs 236 samples >= 50), so the default keeps the pseudobulk gate.

Healthy donors are excluded unless --keep-healthy. Every run writes to
out/<tag>/, so cohorts never overwrite each other.
"""
import argparse
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUTROOT = HERE / 'out'
CART_JSON = OUTROOT / 'cart' / 'bpc_cart_patients.json'
PB_GATES = {'Malignant', 'Normal_PC', 'Interm', 'Normal_Pb'}


@dataclass(frozen=True)
class Cfg:
    gate: str = 'Malignant'
    min_cells: int = 50
    keep_healthy: bool = False

    @property
    def source(self):
        return 'pb' if self.gate in PB_GATES else 'cells'

    @property
    def tag(self):
        t = f'{self.gate.lower()}_ge{self.min_cells}'
        return t + ('_with_healthy' if self.keep_healthy else '')

    @property
    def label(self):
        if self.gate == 'all':
            what = f'≥ {self.min_cells} cells per sample, all cell types'
        elif self.source == 'pb':
            what = f'{self.gate}-gate pseudobulk ≥ {self.min_cells} cells'
        else:
            what = f'≥ {self.min_cells} {self.gate} cells per sample'
        return what + ('' if not self.keep_healthy else ', healthy donors kept')

    @property
    def outdir(self):
        d = OUTROOT / self.tag
        d.mkdir(parents=True, exist_ok=True)
        return d

    @property
    def cache(self):
        return self.outdir / 'bpc_cache.pkl'

    @property
    def results(self):
        return self.outdir / 'bpc_results.json'


def parser(desc=None):
    p = argparse.ArgumentParser(description=desc)
    p.add_argument('--gate', default='Malignant',
                   help="'Malignant' (pseudobulk gate, default), 'all', or a cell population")
    p.add_argument('--min-cells', type=int, default=50)
    p.add_argument('--keep-healthy', action='store_true', help='keep healthy donors')
    return p


def from_args(argv=None, desc=None, extra=None):
    p = parser(desc)
    if extra:
        extra(p)
    a = p.parse_args(argv)
    return Cfg(a.gate, a.min_cells, a.keep_healthy), a
