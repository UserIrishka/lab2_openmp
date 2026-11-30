#!/usr/bin/env python3
import sys

def read_points(path):
    with open(path) as f:
        lines = f.read().strip().splitlines()
    n = int(lines[0].split()[0])
    pts = []
    for line in lines[1:1 + n]:
        x, y = map(float, line.split())
        pts.append((x, y))
    return pts

def read_hull(path):
    with open(path) as f:
        lines = f.read().strip().splitlines()
    m = int(lines[0].split()[0])
    hull = []
    for line in lines[1:1 + m]:
        x, y = map(float, line.split())
        hull.append((x, y))
    return hull

def main():
    if len(sys.argv) != 4:
        print(f"Usage: {sys.argv[0]} points.txt hull.txt out.png", file=sys.stderr)
        sys.exit(1)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    pts = read_points(sys.argv[1])
    hull = read_hull(sys.argv[2])
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    hx = [p[0] for p in hull] + [hull[0][0]]
    hy = [p[1] for p in hull] + [hull[0][1]]

    plt.figure(figsize=(8, 8))
    plt.scatter(xs, ys, s=10, c="0.6", label="points")
    plt.plot(hx, hy, "r-", linewidth=2, label="hull")
    plt.scatter([p[0] for p in hull], [p[1] for p in hull], s=30, c="r")
    plt.gca().set_aspect("equal", adjustable="box")
    plt.legend()
    plt.tight_layout()
    plt.savefig(sys.argv[3], dpi=150)
    print("saved", sys.argv[3])

if __name__ == "__main__":
    main()
