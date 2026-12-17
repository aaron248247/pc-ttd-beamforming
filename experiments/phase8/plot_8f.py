# import numpy as np, matplotlib
# matplotlib.use("Agg")
# import matplotlib.pyplot as plt

# m = np.load("../../results/phase8/8f_meep_t.npz")
# d = np.load("../../results/phase8/8c_res30.npz")
# f = m["f"]

# fig, ax = plt.subplots(1, 4, figsize=(14, 3.5), sharey=True)
# for k in range(4):
#     ax[k].plot(f, np.abs(d["t"][k])**2, "o-", label="FDFD")
#     ax[k].plot(f, np.abs(m["t"][k])**2, "s--", label="MEEP")
#     ax[k].set_title(f"section {k}")
#     ax[k].set_xlabel("f (c/a)")
# ax[0].set_ylabel("|t|$^2$")
# ax[0].legend()
# plt.tight_layout()
# plt.savefig("8f_compare.png", dpi=120)
# print("saved 8f_compare.png")



import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

m = np.load("../../results/phase8/8f_meep_t_robust.npz")
d = np.load("../../results/phase8/8c_res30_robust.npz")
f = m["f"]

fig, ax = plt.subplots(1, 4, figsize=(14, 3.5), sharey=True)
for k in range(4):
    ax[k].plot(f, np.abs(d["t"][k])**2, "o-", label="FDFD")
    ax[k].plot(f, np.abs(m["t"][k])**2, "s--", label="MEEP")
    ax[k].set_title(f"section {k}")
    ax[k].set_xlabel("f (c/a)")
ax[0].set_ylabel("|t|$^2$")
ax[0].legend()
plt.tight_layout()
plt.savefig("8f_compare_robust.png", dpi=120)
print("saved 8f_compare_robust.png")