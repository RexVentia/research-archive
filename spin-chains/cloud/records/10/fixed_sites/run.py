"""Rigorous repeated passage witnesses at two fixed sites of the original tilted half-line."""
from fractions import Fraction as F
from probe import run
field = ('13/2','25/2','39/2','47/2','57/2')
adjacent = ('2','7/2','11/2','7','17/2','10','15','16','18','39/2','21','45/2','55/2')
cases=[(0,F(t)) for t in field]+[(1,F(t)) for t in adjacent]
run(86,cases,'fixed_site_signs.csv')
