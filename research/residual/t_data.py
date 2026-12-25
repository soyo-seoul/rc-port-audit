"""Evaluation of the two independent certifiers on frozen v0.2.0 outputs."""
import sys,csv,json
from pathlib import Path
from fractions import Fraction as F
from multiprocessing import Pool
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT.parent))
from benchmark_ac import scale_cases,extracted,HI,TOL
from rc_port_audit.ac import reduce_ac,certify_multi
