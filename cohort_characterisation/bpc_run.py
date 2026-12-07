# -*- coding: utf-8 -*-
"""Build everything for one cohort rule: cohort cache -> results -> report -> deck.

    python bpc_run.py                                  # Malignant pseudobulk >= 50 cells
    python bpc_run.py --gate all --min-cells 100       # >= 100 cells of any type per sample
    python bpc_run.py --gate all --min-cells 100 --keep-healthy

Outputs land in out/<tag>/. The CAR-T extract (out/cart/) is shared by every
rule and comes from bpc_cart.py, which must run in cart_env first.
"""
import bpc_analysis
import bpc_common
import bpc_make_deck
import bpc_make_report
from bpc_config import CART_JSON, from_args


def main():
    cfg, _ = from_args(desc=__doc__.splitlines()[0])
    if not CART_JSON.exists():
        raise SystemExit(f'{CART_JSON} missing: run bpc_cart.py with cart_env first.')
    bpc_common.load(cfg, force=True)
    bpc_analysis.main(cfg)
    bpc_make_report.main(cfg)
    bpc_make_deck.main(cfg)
    print(f'done: {cfg.outdir}')


if __name__ == '__main__':
    main()
