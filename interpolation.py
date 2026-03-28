#!/usr/bin/env python3
"""interpolation - Polynomial and spline interpolation."""
import argparse, json

def lagrange(points, x):
    n = len(points); result = 0
    for i in range(n):
        xi, yi = points[i]
        term = yi
        for j in range(n):
            if i != j: term *= (x - points[j][0]) / (xi - points[j][0])
        result += term
    return result

def newton_divided_diff(points):
    n = len(points)
    coeff = [p[1] for p in points]
    for j in range(1, n):
        for i in range(n-1, j-1, -1):
            coeff[i] = (coeff[i]-coeff[i-1])/(points[i][0]-points[i-j][0])
    return coeff

def newton_eval(points, coeff, x):
    n = len(coeff); result = coeff[-1]
    for i in range(n-2, -1, -1):
        result = result*(x-points[i][0]) + coeff[i]
    return result

def cubic_spline(points, x):
    n = len(points) - 1
    h = [points[i+1][0]-points[i][0] for i in range(n)]
    alpha = [0] + [3/h[i]*(points[i+1][1]-points[i][1])-3/h[i-1]*(points[i][1]-points[i-1][1]) for i in range(1,n)]
    l = [1]+[0]*n; mu = [0]*n; z = [0]*(n+1)
    for i in range(1, n):
        l[i] = 2*(points[i+1][0]-points[i-1][0])-h[i-1]*mu[i-1]
        mu[i] = h[i]/l[i]; z[i] = (alpha[i]-h[i-1]*z[i-1])/l[i]
    l[n] = 1; c = [0]*(n+1); b = [0]*n; d = [0]*n
    for j in range(n-1, -1, -1):
        c[j] = z[j]-mu[j]*c[j+1]
        b[j] = (points[j+1][1]-points[j][1])/h[j]-h[j]*(c[j+1]+2*c[j])/3
        d[j] = (c[j+1]-c[j])/(3*h[j])
    for i in range(n):
        if points[i][0] <= x <= points[i+1][0]:
            dx = x-points[i][0]
            return points[i][1]+b[i]*dx+c[i]*dx**2+d[i]*dx**3
    return None

def main():
    p = argparse.ArgumentParser(description="Interpolation")
    p.add_argument("-m", "--method", choices=["lagrange","newton","spline","all"], default="all")
    p.add_argument("-x", type=float, default=2.5, help="Point to evaluate")
    p.add_argument("--demo", action="store_true")
    p.add_argument("--points", help="JSON [[x,y],...]")
    args = p.parse_args()
    if args.points:
        pts = json.loads(args.points)
    else:
        import math
        pts = [(i, math.sin(i)) for i in range(0, 7)]
    x = args.x
    methods = {"lagrange": lambda: lagrange(pts, x),
               "newton": lambda: newton_eval(pts, newton_divided_diff(pts), x),
               "spline": lambda: cubic_spline(pts, x)}
    if args.method == "all":
        import math
        exact = math.sin(x) if not args.points else "?"
        for name, fn in methods.items():
            try: v = fn(); print(f"  {name:>10s}: {v:.10f}")
            except: print(f"  {name:>10s}: error")
        if isinstance(exact, float): print(f"  {'exact':>10s}: {exact:.10f}")
    else:
        print(methods[args.method]())

if __name__ == "__main__":
    main()
