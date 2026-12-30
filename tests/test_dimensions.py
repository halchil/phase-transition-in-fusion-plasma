"""次元整合性: 数値ではなく単位(SI基本単位の指数)だけを追跡して主要方程式を検査する。"""
import pytest
from fractions import Fraction as F
class U:
    def __init__(s, kg=0, m=0, s_=0): s.d = (F(kg), F(m), F(s_))
    def __mul__(a, b): r = U(); r.d = tuple(x+y for x, y in zip(a.d, b.d)); return r
    def __truediv__(a, b): r = U(); r.d = tuple(x-y for x, y in zip(a.d, b.d)); return r
    def __pow__(a, k): r = U(); r.d = tuple(x*F(k) for x in a.d); return r
    def __add__(a, b): assert a.d == b.d, (a.d, b.d); return a
    __sub__ = __add__
    def __eq__(a, b): return a.d == b.d
one, J, m, s = U(), U(1, 2, -2), U(0, 1), U(0, 0, 1); W = J/s; n = one/m**3; sv = m**3/s; T = J; tau = s; p = W/m**3; chi = m**2/s
CB = W*m**3/T**F(1, 2); w = n*T; lam = one/s
def test_balance(): assert w/s == p+n*n*sv*J-w/tau-CB*n**2*T**F(1, 2)
def test_lawson(): assert n*tau == T/(sv*J-CB*T**F(1, 2)*one)
def test_radial(): assert w/s == one/m*(m*chi*w/m)/m+p-w/tau
def test_particles(): assert n/s == n*n*sv-n/tau
def test_similarity(): assert n*m**2/chi == n*s and p*m**2/(n*chi) == T
def test_similarity_p_group(): assert p*m**2/(n*chi) == J
def test_sde():
    g = (s**F(1, 2))*T/tau; assert T == (T/s)*s+g*(s**F(1, 2)); assert T/s == g*(g/T)            # dW ~ s^1/2, Ito drift
def test_fp_exponent(): g2 = s*(T/tau)**2; assert one == (T/s)/g2*T
def test_front(): assert chi/(m/s) == m; assert T/s == chi*T/m**2+(m/s)*T/m
def test_variance(): assert T**2 == (s*(T/tau)**2)/lam
def test_detects_error():
    with pytest.raises(AssertionError): n*n*sv*J-w      # power density minus energy density
