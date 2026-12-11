"""Rational positive-polynomial bounds for the uniform adjacent K=2 NK model."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb
import json


@cache
def binomial_shift(n, constant, slope):
    return tuple(comb(n,j)*constant**(n-j)*slope**j for j in range(n+1))


@cache
def anti(j,k,endpoint):
    """Antiderivative in z of z^j (s+z-k)^3 at the specified endpoint."""
    values = defaultdict(Q)
    if endpoint == "zero":
        return values
    for u in range(4):
        m = j+u+1
        p = 3-u
        weight = Q(comb(3,u),m)
        if endpoint == "cut":
            for order,v in enumerate(binomial_shift(m+p,-k,1)):
                values[order, 0] += weight*((-1)**m)*v
        else:
            by_s = binomial_shift(p,-k,1)
            by_b = (1,) if endpoint == "one" else binomial_shift(m,1,-1)
            for order,x in enumerate(by_s):
                for power,y in enumerate(by_b):
                    values[order, power] += weight*x*y
    return {key:value for key,value in values.items() if value}


def transfer(test):
    result = []
    for high in (False,True):
        by_sum_y = defaultdict(Q)
        for k,alpha in enumerate((1,-3,3)):
            if k==2 and not high:
                continue
            # All nonzero kernel pieces on this output triangle.
            if k==2:
                spans = ((test[1],"one","cut"),)
            else:
                low_endpoint = "cut" if k==1 and not high else "zero"
                spans = ((test[0],"split",low_endpoint),(test[1],"one","split"))
            for poly,right,left in spans:
                for (i,j),coef in poly.items():
                    for endpoint,signature in ((right,1),(left,-1)):
                        weight = Q(alpha*signature,6)*coef
                        for (s,b),value in anti(j,k,endpoint).items():
                            by_sum_y[s, b+i] += weight*value
        ordinary = defaultdict(Q)
        for (s,b),coef in by_sum_y.items():
            for i in range(s+1):
                ordinary[i, s-i+b] += comb(s,i)*coef
        result.append({key:value for key,value in ordinary.items() if value})
    return result


def cheb_seed(low,high):
    degree = 10
    polys = [(1,),(-1,2)]
    for _ in range(2,degree+1):
        a,b = polys[-2:]
        polys.append(tuple(-2*(b[i] if i<len(b) else 0)+4*(b[i-1] if i else 0)
                           -(a[i] if i<len(a) else 0) for i in range(len(b)+1)))
    terms = [(i,j) for i in range(degree+1) for j in range(degree+1-i)]
    result = []
    for coefficients in (low,high):
        out=defaultdict(Q)
        for (i,j),coef in zip(terms,coefficients,strict=True):
            for a,x in enumerate(polys[i]):
                for b,y in enumerate(polys[j]):
                    out[a, b] += Q(coef*x*y,10**12)
        result.append({key:value for key,value in out.items() if value})
    return result


def transform(poly,x0,xstep,y0,ystep):
    out = defaultdict(Q)
    for (i,j),coef in poly.items():
        for a,x in enumerate(binomial_shift(i,x0,xstep)):
            for b,y in enumerate(binomial_shift(j,y0,ystep)):
                out[a, b] += coef*x*y
    return out


def compare_region(test,image,degree,region):
    g = transform(test,*region)
    tg = transform(image,*region)
    weights = {(i,j):Q(1,comb(degree,i+j)*comb(i+j,i))
               for i in range(degree+1) for j in range(degree+1-i)}
    gd = {key:weight*g[key] for key,weight in weights.items()}
    td = {key:weight*tg[key] for key,weight in weights.items()}
    for i in range(degree+1):
        for j in range(degree+1-i):
            gcoef = tcoef = 0
            for a in range(i+1):
                for b in range(j+1):
                    mult=comb(i,a)*comb(j,b)
                    gcoef += mult*gd[a,b]
                    tcoef += mult*td[a,b]
            if gcoef<=0:
                raise ArithmeticError("the polynomial test function is not certified positive")
            yield tcoef/gcoef


def bounds(test,image):
    degree=max(sum(key) for p in image for key in p)
    low,high=Q(1),Q(0)
    step = Q(1,2)
    for low_region in ((0,step,0,step),(step,step,0,step),
                       (0,step,step,step),(step,-step,step,-step)):
        a,ax,b,bx=low_region
        high_region=(1-a,-ax,1-b,-bx)
        for region,g,tg in zip((low_region,high_region),test,image,strict=True):
            for ratio in compare_region(g,tg,degree,region):
                low=min(low,ratio)
                high=max(high,ratio)
    return low,high


LOWER = "0.6224360556831954"
UPPER = "0.6224360556832143"
LIFTS = 5


def main():
    corners = transfer(({(0, 0): Q(1)}, {(0, 0): Q(1)}))
    assert corners[0][0, 0] == Q(1, 24)
    assert sum(corners[1].values()) == Q(23, 24)
    test = cheb_seed(SEED_LOW, SEED_HIGH)
    for _ in range(LIFTS):
        test = transfer(test)
    low, high = bounds(test, transfer(test))
    if not Q(LOWER) <= low <= high <= Q(UPPER):
        raise ArithmeticError("the exact Bernstein ratio interval escapes the claim")
    print(json.dumps({"interval": [LOWER, UPPER]}))


SEED_LOW = (
    445289191821, 339556816772, 8543874410, -14770939066, -1759927244, 185294577, 25864849, -2507564,
    -191185, 31066, 1451, 169381835174, 13913253675, -55598068769, -11404628297, 431939933,
    191689298, -8893798, -1690537, 189168, 12672, -25437190756, -47201496004, -11075417521,
    224062671, 218650739, -1029133, -1574228, 302083, 24058, -7441914182, -4797309428,
    186475965, 122983433, 6306866, 1186500, 478812, 37749, -181883186, 171378837,
    21483263, 7618180, 3370729, 689623, 57628, 38438597, -4215079, 5146375,
    2905157, 657475, 64797, -1588301, 2504189, 1405505, 363060, 44027,
    227384, 390561, 106155, 15678, 29727, 7886, 1339, -987,
    -932, -125,
)


SEED_HIGH = (
    472383486189, 342736039947, 32189306868, -13109697386, -540227182, 286682456, 12723441, -5156701,
    200949, 24826, -2164, 171567525759, 86002340422, -51628469997, -108316236, 1261436563,
    58328230, -33467916, 2252117, 62565, -11395, -1177643402, -46200294082, 6746575512,
    1040144824, 34966056, -54813117, 7252353, -407827, 7416, -7993898136, 7473362730,
    29497093, 58143110, -65685416, 14194343, -1632012, 94676, 1421241368, -439520029,
    73939907, -56014227, 17257135, -2825454, 226723, -87378352, 42784126, -30828932,
    12893490, -2768293, 286280, 4017761, -9063280, 5688161, -1597958, 209969,
    -628002, 1352076, -521850, 87752, 78997, -89058, 18615, -3101,
    1253, -46,
)


if __name__ == "__main__":
    main()
