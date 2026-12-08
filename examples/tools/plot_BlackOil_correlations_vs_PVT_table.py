#!/usr/bin/env python3
# SPDX-FileCopyrightText: © 2026 The openCSMP project
#
# SPDX-License-Identifier: LGPL-3.0-only
"""Plots the comparison written by PressureDependentBlackOilProperties_Example:
   PVT table (BlackOilProject.ptb) vs. black-oil correlations initialised from it.

   usage: plot_BlackOil_correlations_vs_PVT_table.py BlackOil_correlations_vs_PVT_table.csv [output.png]
   (run in example_outputs/PressureDependentBlackOilProperties_Example/; requires numpy and matplotlib)
"""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
d = np.genfromtxt(sys.argv[1], delimiter=",", skip_header=1)
p = d[:,0]/1e6
panels = [("Oil density", "kg/m³", d[:,1], d[:,2], 1.0),
          ("Oil viscosity", "mPa·s", d[:,3], d[:,4], 1e3),
          ("Oil compressibility", "1/GPa", d[:,5], d[:,6], 1e9)]
fig, axes = plt.subplots(2, 3, figsize=(14, 7.5), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
for k, (name, unit, tab, cor, f) in enumerate(panels):
    ax, ex = axes[0, k], axes[1, k]
    ax.plot(p, tab*f, "o", ms=4, color="#1f4e79", label="Petroleum Experts PVT table")
    ax.plot(p, cor*f, "-", lw=2, color="#d9822b", label="openCSMP correlations")
    ax.set_title(name); ax.set_ylabel(unit); ax.grid(alpha=.3)
    err = (cor-tab)/tab*100
    ex.plot(p, err, "-", color="#d9822b"); ex.axhline(0, color="k", lw=.7)
    ex.set_ylabel("deviation [%]"); ex.set_xlabel("pressure [MPa]"); ex.grid(alpha=.3)
    ex.text(0.02, 0.06, f"mean |dev| {np.mean(abs(err)):.1f} %, max {np.max(abs(err)):.1f} %", transform=ex.transAxes, fontsize=9)
axes[0,0].legend(loc="best", fontsize=9)
fig.suptitle("BlackOilProject.ptb vs. undersaturated black-oil correlations (T = 258 °F, Pb = 3233 psia = 22.3 MPa)\n"
             "Standing (Rs, density), Vasquez-Beggs (compressibility, Bo), Abdul-Majeed (viscosity)", fontsize=11)
fig.tight_layout()
out = sys.argv[2] if len(sys.argv) > 2 else "BlackOil_correlations_vs_PVT_table.png"
fig.savefig(out, dpi=120)
print("written", out)
