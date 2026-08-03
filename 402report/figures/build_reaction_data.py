"""
Read F/val.xlsx (column layout: t, F_ABQ, t, F_UEL) and write a
plain-text data file for pgfplots.

Output: figures/reaction.dat with columns
    t   ux   F_abq   F_uel   diff_pct
where t is the step-time fraction in [0, 1], ux = 2 t is the
prescribed x-displacement of the loaded face, F_abq is the reaction
of the built-in C3D8 + *Hyperelastic, neo hooke run, F_uel is the
reaction of the U1 user-element run, and diff_pct is the relative
difference 100 (F_uel - F_abq) / F_abq.
"""

import os
import openpyxl

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC  = os.path.join(ROOT, 'F', 'val.xlsx')
OUT  = os.path.join(ROOT, 'figures', 'reaction.dat')

wb = openpyxl.load_workbook(SRC, data_only=True)
ws = wb['xyToExcel']

with open(OUT, 'w') as f:
    f.write('t  ux  F_abq  F_uel  diff_pct\n')
    for row in ws.iter_rows(values_only=True):
        t1, fa, t2, fu = row
        if t1 is None:
            continue
        if abs(t1) < 1.0e-12 and abs(fa) < 1.0e-9 and abs(fu) < 1.0e-9:
            f.write('0.0  0.0  0.0  0.0  0.0\n')
            continue
        ux = 2.0 * t1
        diff = 100.0 * (fu - fa) / fa if fa else 0.0
        f.write('{:.6f}  {:.6f}  {:.6f}  {:.6f}  {:.6e}\n'
                .format(t1, ux, fa, fu, diff))

print('wrote', OUT)
