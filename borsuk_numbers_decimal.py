import numpy as np
from itertools import chain, combinations
from decimal import Decimal, getcontext, ROUND_HALF_UP

prec = 100
precision_final = Decimal("1E-10")
getcontext().prec = prec
D = Decimal

def fmt(v):
    return v.quantize(precision_final, rounding=ROUND_HALF_UP)

def diam_tau(n):
    alpha = (D(1) / D(2)).sqrt()
    a = [D(-1)] * (n + 1)
    b = [D(-1)] * (n + 1)

    for k in range(1, n + 1):
        a[k] = (D(k + 1) / (D(2) * D(n + 1) * D(n + 1 - k))).sqrt()
        b[k] = (alpha - D(n - k + 1) * a[k]) / D(k)

    points_list = [tuple([D(0)] * (n + 1))]

    subsets_list = chain.from_iterable(
        combinations(range(n), r) for r in range(n + 1)
    )
    for l in subsets_list:
        if len(l) == 0:
            continue
        k = len(l)
        point = [a[k]] * (n + 1)
        for i in l:
            point[i + 1] = b[k]
        points_list.append(tuple(point))

    m = D(0)
    for v in points_list:
        for w in points_list:
            dist2 = sum((vi - wi) ** 2 for vi, wi in zip(v, w))
            if dist2 >= m:
                m = dist2

    s = m.sqrt()
    return s
###########################################################

delta = D("0.9929518")
s = diam_tau(3)
R = (D(3) / D(8)).sqrt() * delta
if R <= (D(1) / D(3)).sqrt():
    print("ERROR!")
x = ((D(12) * R**2 - D(4)) / (D(4) * R**2 - D(1))).sqrt()

t = D(6) * R + (D(1) / R)
eps = (t - (t * t - D(16)).sqrt()) / D(8)
DiamLassak1 = D(2) * (D(2) * R * eps - eps**2).sqrt()

DiamBikeev = (D(1) + ((D(1) - x) * D(3)) / (D(2) * (D(1) - (D(3) / D(8)).sqrt()))) * s

d = R
e = D("0.5") + (D(2) / D(5)) * ((D(3) / D(8)).sqrt() - R)
g = D("0.21") - (D(3) / D(5)) * ((D(3) / D(8)).sqrt() - d)

AD = (D(1) + D(2) * d * e - (e / d) - D(2) * g * (D(2) * d * e - e**2).sqrt()).sqrt()
BC = (D(1) + D(2) * d * e - (e / d) - D(2) * g * (D(1) - (D(1) / (D(4) * d * d))).sqrt()).sqrt()
AN = (D(2) + D(2) * d * e - D(2) * d * g - (e / d) - D(2) * (d - g) * (D(1) - (d - e)**2).sqrt()).sqrt()
BM = (D(1) + D(2) * d * e - (e / (D(2) * d)) * (D(1) + (D(3) * (D(4) * d * d - D(1))).sqrt()) - (g / (D(2) * d)) * ((D(4) * d * d - D(1)).sqrt() - D(3).sqrt())).sqrt()
PF = (D(1) + e**2 + g**2 - (e / d) + (D(1) - D(2) * d * d) * g / (d * (D(4) * d * d - D(1)).sqrt())).sqrt()
RE = (D(1) - g * (D(2) * d - (D(1) / d)) + D(2) * e * (d - (D(1) - g**2).sqrt())).sqrt()

DiamRaigor = max(AD, BC, AN, BM, PF, RE)
Diam = max(DiamRaigor, DiamBikeev)

print("Оценка d_3^5: ", fmt(Diam))
######################################################

n = 4
s = diam_tau(n)
delta = D("0.99817667")
R = (D(n) / (D(2) * D(n + 1))).sqrt() * delta
if R < (D(n - 1) / (D(2) * D(n))).sqrt():
    print("ERROR!")
x = ((D(4) * n * R**2 - D(2) * n + D(2)) / (D(2) * (n - 1) * R**2 - D(n) + D(2))).sqrt()

t = D(6) * R + (D(1) / R)
eps = (t - (t * t - D(16)).sqrt()) / D(8)
DiamLassak1 = D(2) * (D(2) * R * eps - eps**2).sqrt()

DiamBikeev = (D(1) + ((D(1) - x) * D(n)) / (D(2) * (D(1) - (D(n) / (D(2) * D(n + 1))).sqrt()))) * s

if DiamBikeev > D(1):
    print("ERROR!")
Diam = max(DiamLassak1, DiamBikeev)

print("Оценка d_4^9: ", fmt(Diam))
######################################################

n = 5
s = diam_tau(n)
delta = D("0.99938787")
R = (D(n) / (D(2) * D(n + 1))).sqrt() * delta
if R < (D(n - 1) / (D(2) * D(n))).sqrt():
    print("ERROR!")
x = ((D(4) * n * R**2 - D(2) * n + D(2)) / (D(2) * (n - 1) * R**2 - D(n) + D(2))).sqrt()

t = D(6) * R + (D(1) / R)
eps = (t - (t * t - D(16)).sqrt()) / D(8)
DiamLassak1 = D(2) * (D(2) * R * eps - eps**2).sqrt()

DiamBikeev = (D(1) + ((D(1) - x) * D(n)) / (D(2) * (D(1) - (D(n) / (D(2) * D(n + 1))).sqrt()))) * s

if DiamBikeev > D(1):
    print("ERROR!")
Diam = max(DiamLassak1, DiamBikeev)

print("Оценка d_5^17: ", fmt(Diam))
