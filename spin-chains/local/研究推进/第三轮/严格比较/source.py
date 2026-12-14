"""Shared paths for half-line numerics and previous certified checkpoints."""
import sys
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
PREV=HERE.parents[1]/'第二轮'
sys.path[:0]=[str(PREV/'频率/严格核验'),str(PREV/'回波'),str(HERE.parents[1]/'第28格')]
from recover_nodes import old,record,lower,trace_error,WORK
from volume import volume,old as collar,GRID,D
from bell_sites import mixed_coord,arc_interval,clip
from split_sharp import bulk
from retime import moments
from lie_coeff import bound
from gamma_bound import decimal
