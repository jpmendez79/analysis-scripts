import argparse
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

NUM_dm2 = 60
NUM_ttt = 60
NUM_g2 = 60

DM2_LO, DM2_HI = -1, 2
TTT_LO, TTT_HI = -3, 0
G2_LO,  G2_HI  = -3, 1

def center(idx, n, lo, hi):
    """Bin center (in log10 space) for bin index idx."""
    return lo + (idx + 0.5) * (hi - lo) / n

parser = argparse.ArgumentParser(description="Plot 3D parameter grid.")
parser.add_argument("points_file", nargs="?", default=None,
                    help="Optional space-separated file; cols 2,3,4 = ttt, dm2, g2 (linear values)")
args = parser.parse_args()

# 1D log10 bin centers for each axis
log_ttt = center(np.arange(NUM_ttt), NUM_ttt, TTT_LO, TTT_HI)
log_dm2 = center(np.arange(NUM_dm2), NUM_dm2, DM2_LO, DM2_HI)
log_g2  = center(np.arange(NUM_g2),  NUM_g2,  G2_LO,  G2_HI)

# Full 3D grid: every (ttt, dm2, g2) combination
TTT, DM2, G2 = np.meshgrid(log_ttt, log_dm2, log_g2, indexing="ij")

fig, ax = plt.subplots(subplot_kw={"projection": "3d"}, figsize=(8, 7))

# Grid points, in log10 space
ax.scatter(TTT.ravel(), DM2.ravel(), G2.ravel(), s=1, alpha=0.3, label="grid")

# Optional points from file, drawn as red dots
if args.points_file is not None:
    # Columns 2,3,4 (1-based) -> usecols 1,2,3 (0-based); ndmin=2 handles a one-line file
    pts = np.loadtxt(args.points_file, usecols=(1, 2, 3), ndmin=2)
    pts = np.log10(pts)  # file holds 10**PAR; convert to log10 to match the grid
    ax.scatter(pts[:, 0], pts[:, 1], pts[:, 2],
               c="red", s=20, depthshade=False, label=args.points_file)
    ax.legend()

# Label ticks as powers of 10
pow10 = FuncFormatter(lambda v, _: rf"$10^{{{v:g}}}$")
ax.xaxis.set_major_formatter(pow10)
ax.yaxis.set_major_formatter(pow10)
ax.zaxis.set_major_formatter(pow10)

ax.set_xlabel("ttt")
ax.set_ylabel("dm2")
ax.set_zlabel("g2")
plt.tight_layout()
plt.show()

# import matplotlib.pyplot as plt
# import numpy as np
# from matplotlib.ticker import LinearLocator

# NUM_dm2 = 60
# NUM_ttt = 60
# NUM_g2 = 60

# DM2_LO = -1
# DM2_HI = 2
# TTT_LO = -3
# TTT_HI = 0
# G2_LO = -3
# G2_HI = 1

# def center(idx, n, lo, hi):
#     return lo + (idx + 0.5) * (hi - lo) / n
# x = np.arange(0, 60)
# ttt = (lambda val: TTT_LO + (val + 0.5) * (TTT_HI - TTT_LO) / NUM_ttt)(x)
# ttt = np.pow(10, ttt)

# dm2 = (lambda val: DM2_LO + (val + 0.5) * (DM2_HI - DM2_LO) / NUM_dm2)(x)
# dm2 = np.pow(10, dm2)

# g2 = (lambda val: G2_LO + (val + 0.5) * (G2_HI - G2_LO) / NUM_g2)(x)
# g2 = np.pow(10, g2)




# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})

# # X = np.arange(-5, 5, 0.25)
# # Y = np.arange(-5, 5, 0.25)
# # X, Y = np.meshgrid(X, Y)
# # R = np.sqrt(X**2 + Y**2)
# # Z = np.sin(R)

# surf = ax.scatter(ttt, dm2, g2)

# # ax.set_zlim(-1.01, 1.01)
# # ax.zaxis.set_major_locator(LinearLocator(10))
# # ax.zaxis.set_major_formatter('{x:.02f}')

# # fig.colorbar(surf, shrink=0.5, aspect=5)
# plt.show()
