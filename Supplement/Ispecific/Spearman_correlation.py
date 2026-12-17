#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Feb 23 09:54:48 2026

@author: bipul
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import statsmodels.api as sm
from scipy.stats import spearmanr


C_intra_1 = "community_outcomes_C1.xlsx"
C_intra_01 = "community_outcomes_C0.1.xlsx"
C_intra_03 = "community_outcomes_C0.3.xlsx"
C_intra_05 = "community_outcomes_C0.5.xlsx"
C_intra_07 = "community_outcomes_C0.7.xlsx"
C_intra_13 = "community_outcomes_C1.3.xlsx"
C_intra_15 = "community_outcomes_C1.5.xlsx"
C_intra_17 = "community_outcomes_C1.7.xlsx"
C_intra_2 = "community_outcomes_C2.xlsx"

df_1 = pd.read_excel(C_intra_1)
df_01 = pd.read_excel(C_intra_01)
df_03 = pd.read_excel(C_intra_03)
df_05 = pd.read_excel(C_intra_05)
df_07 = pd.read_excel(C_intra_07)
df_13 = pd.read_excel(C_intra_13)
df_15 = pd.read_excel(C_intra_15)
df_17 = pd.read_excel(C_intra_17)
df_2 = pd.read_excel(C_intra_2)

#print(df.head())
L_1 = df_1["Total_links"].values
D_1 = df_1["Diversity"].values
B_1 = df_1["Total_biomass"].values
S_1 = df_1["Stability"].values
T_1 = df_1["Mean_trophic_level"].values

L_01 = df_01["Total_links"].values
D_01 = df_01["Diversity"].values
B_01 = df_01["Total_biomass"].values
S_01 = df_01["Stability"].values
T_01 = df_01["Mean_trophic_level"].values

L_03 = df_03["Total_links"].values
D_03 = df_03["Diversity"].values
B_03 = df_03["Total_biomass"].values
S_03 = df_03["Stability"].values
T_03 = df_03["Mean_trophic_level"].values

L_05 = df_05["Total_links"].values
D_05 = df_05["Diversity"].values
B_05 = df_05["Total_biomass"].values
S_05 = df_05["Stability"].values
T_05 = df_05["Mean_trophic_level"].values

L_07 = df_07["Total_links"].values
D_07 = df_07["Diversity"].values
B_07 = df_07["Total_biomass"].values
S_07 = df_07["Stability"].values
T_07 = df_07["Mean_trophic_level"].values

L_13 = df_13["Total_links"].values
D_13 = df_13["Diversity"].values
B_13 = df_13["Total_biomass"].values
S_13 = df_13["Stability"].values
T_13 = df_13["Mean_trophic_level"].values

L_15 = df_15["Total_links"].values
D_15 = df_15["Diversity"].values
B_15 = df_15["Total_biomass"].values
S_15 = df_15["Stability"].values
T_15 = df_15["Mean_trophic_level"].values

L_17 = df_17["Total_links"].values
D_17 = df_17["Diversity"].values
B_17 = df_17["Total_biomass"].values
S_17 = df_17["Stability"].values
T_17 = df_17["Mean_trophic_level"].values

L_2 = df_2["Total_links"].values
D_2 = df_2["Diversity"].values
B_2 = df_2["Total_biomass"].values
S_2 = df_2["Stability"].values
T_2 = df_2["Mean_trophic_level"].values


#mask = D>10
#X = sm.add_constant(X)   # adds intercept
#model = sm.OLS(Y, X).fit()
rho_DS_1, pval_DS_1 = spearmanr(D_1, -S_1, nan_policy= 'omit')
rho_DB_1, pval_DB_1 = spearmanr(D_1, B_1, nan_policy= 'omit')
rho_DT_1, pval_DT_1 = spearmanr(D_1, T_1, nan_policy= 'omit')
rho_DL_1, pval_DL_1 = spearmanr(D_1, L_1, nan_policy= 'omit')
rho_LS_1, pval_LS_1 = spearmanr(L_1, -S_1, nan_policy= 'omit')
rho_LB_1, pval_LB_1 = spearmanr(L_1, B_1, nan_policy= 'omit')
rho_LT_1, pval_LT_1 = spearmanr(L_1, T_1, nan_policy= 'omit')
rho_TS_1, pval_TS_1 = spearmanr(T_1, -S_1, nan_policy= 'omit')
rho_TB_1, pval_TB_1 = spearmanr(T_1, B_1, nan_policy= 'omit')
rho_BS_1, pval_BS_1 = spearmanr(B_1, -S_1, nan_policy= 'omit')

rho_DS_01, pval_DS_01 = spearmanr(D_01, -S_01, nan_policy= 'omit')
rho_DB_01, pval_DB_01 = spearmanr(D_01, B_01, nan_policy= 'omit')
rho_DT_01, pval_DT_01 = spearmanr(D_01, T_01, nan_policy= 'omit')
rho_DL_01, pval_DL_01 = spearmanr(D_01, L_01, nan_policy= 'omit')
rho_LS_01, pval_LS_01 = spearmanr(L_01, -S_01, nan_policy= 'omit')
rho_LB_01, pval_LB_01 = spearmanr(L_01, B_01, nan_policy= 'omit')
rho_LT_01, pval_LT_01 = spearmanr(L_01, T_01, nan_policy= 'omit')
rho_TS_01, pval_TS_01 = spearmanr(T_01, -S_01, nan_policy= 'omit')
rho_TB_01, pval_TB_01 = spearmanr(T_01, B_01, nan_policy= 'omit')
rho_BS_01, pval_BS_01 = spearmanr(B_01, -S_01, nan_policy= 'omit')

rho_DS_03, pval_DS_03 = spearmanr(D_03, -S_03, nan_policy= 'omit')
rho_DB_03, pval_DB_03 = spearmanr(D_03, B_03, nan_policy= 'omit')
rho_DT_03, pval_DT_03 = spearmanr(D_03, T_03, nan_policy= 'omit')
rho_DL_03, pval_DL_03 = spearmanr(D_03, L_03, nan_policy= 'omit')
rho_LS_03, pval_LS_03 = spearmanr(L_03, -S_03, nan_policy= 'omit')
rho_LB_03, pval_LB_03 = spearmanr(L_03, B_03, nan_policy= 'omit')
rho_LT_03, pval_LT_03 = spearmanr(L_03, T_03, nan_policy= 'omit')
rho_TS_03, pval_TS_03 = spearmanr(T_03, -S_03, nan_policy= 'omit')
rho_TB_03, pval_TB_03 = spearmanr(T_03, B_03, nan_policy= 'omit')
rho_BS_03, pval_BS_03 = spearmanr(B_03, -S_03, nan_policy= 'omit')

rho_DS_05, pval_DS_05 = spearmanr(D_05, -S_05, nan_policy= 'omit')
rho_DB_05, pval_DB_05 = spearmanr(D_05, B_05, nan_policy= 'omit')
rho_DT_05, pval_DT_05 = spearmanr(D_05, T_05, nan_policy= 'omit')
rho_DL_05, pval_DL_05 = spearmanr(D_05, L_05, nan_policy= 'omit')
rho_LS_05, pval_LS_05 = spearmanr(L_05, -S_05, nan_policy= 'omit')
rho_LB_05, pval_LB_05 = spearmanr(L_05, B_05, nan_policy= 'omit')
rho_LT_05, pval_LT_05 = spearmanr(L_05, T_05, nan_policy= 'omit')
rho_TS_05, pval_TS_05 = spearmanr(T_05, -S_05, nan_policy= 'omit')
rho_TB_05, pval_TB_05 = spearmanr(T_05, B_05, nan_policy= 'omit')
rho_BS_05, pval_BS_05 = spearmanr(B_05, -S_05, nan_policy= 'omit')

rho_DS_07, pval_DS_07 = spearmanr(D_07, -S_07, nan_policy= 'omit')
rho_DB_07, pval_DB_07 = spearmanr(D_07, B_07, nan_policy= 'omit')
rho_DT_07, pval_DT_07 = spearmanr(D_07, T_07, nan_policy= 'omit')
rho_DL_07, pval_DL_07 = spearmanr(D_07, L_07, nan_policy= 'omit')
rho_LS_07, pval_LS_07 = spearmanr(L_07, -S_07, nan_policy= 'omit')
rho_LB_07, pval_LB_07 = spearmanr(L_07, B_07, nan_policy= 'omit')
rho_LT_07, pval_LT_07 = spearmanr(L_07, T_07, nan_policy= 'omit')
rho_TS_07, pval_TS_07 = spearmanr(T_07, -S_07, nan_policy= 'omit')
rho_TB_07, pval_TB_07 = spearmanr(T_07, B_07, nan_policy= 'omit')
rho_BS_07, pval_BS_07 = spearmanr(B_07, -S_07, nan_policy= 'omit')

rho_DS_13, pval_DS_13 = spearmanr(D_13, -S_13, nan_policy= 'omit')
rho_DB_13, pval_DB_13 = spearmanr(D_13, B_13, nan_policy= 'omit')
rho_DT_13, pval_DT_13 = spearmanr(D_13, T_13, nan_policy= 'omit')
rho_DL_13, pval_DL_13 = spearmanr(D_13, L_13, nan_policy= 'omit')
rho_LS_13, pval_LS_13 = spearmanr(L_13, -S_13, nan_policy= 'omit')
rho_LB_13, pval_LB_13 = spearmanr(L_13, B_13, nan_policy= 'omit')
rho_LT_13, pval_LT_13 = spearmanr(L_13, T_13, nan_policy= 'omit')
rho_TS_13, pval_TS_13 = spearmanr(T_13, -S_13, nan_policy= 'omit')
rho_TB_13, pval_TB_13 = spearmanr(T_13, B_13, nan_policy= 'omit')
rho_BS_13, pval_BS_13 = spearmanr(B_13, -S_13, nan_policy= 'omit')

rho_DS_15, pval_DS_15 = spearmanr(D_15, -S_15, nan_policy= 'omit')
rho_DB_15, pval_DB_15 = spearmanr(D_15, B_15, nan_policy= 'omit')
rho_DT_15, pval_DT_15 = spearmanr(D_15, T_15, nan_policy= 'omit')
rho_DL_15, pval_DL_15 = spearmanr(D_15, L_15, nan_policy= 'omit')
rho_LS_15, pval_LS_15 = spearmanr(L_15, -S_15, nan_policy= 'omit')
rho_LB_15, pval_LB_15 = spearmanr(L_15, B_15, nan_policy= 'omit')
rho_LT_15, pval_LT_15 = spearmanr(L_15, T_15, nan_policy= 'omit')
rho_TS_15, pval_TS_15 = spearmanr(T_15, -S_15, nan_policy= 'omit')
rho_TB_15, pval_TB_15 = spearmanr(T_15, B_15, nan_policy= 'omit')
rho_BS_15, pval_BS_15 = spearmanr(B_15, -S_15, nan_policy= 'omit')

rho_DS_17, pval_DS_17 = spearmanr(D_17, -S_17, nan_policy= 'omit')
rho_DB_17, pval_DB_17 = spearmanr(D_17, B_17, nan_policy= 'omit')
rho_DT_17, pval_DT_17 = spearmanr(D_17, T_17, nan_policy= 'omit')
rho_DL_17, pval_DL_17 = spearmanr(D_17, L_17, nan_policy= 'omit')
rho_LS_17, pval_LS_17 = spearmanr(L_17, -S_17, nan_policy= 'omit')
rho_LB_17, pval_LB_17 = spearmanr(L_17, B_17, nan_policy= 'omit')
rho_LT_17, pval_LT_17 = spearmanr(L_17, T_17, nan_policy= 'omit')
rho_TS_17, pval_TS_17 = spearmanr(T_17, -S_17, nan_policy= 'omit')
rho_TB_17, pval_TB_17 = spearmanr(T_17, B_17, nan_policy= 'omit')
rho_BS_17, pval_BS_17 = spearmanr(B_17, -S_17, nan_policy= 'omit')

rho_DS_2, pval_DS_2 = spearmanr(D_2, -S_2, nan_policy= 'omit')
rho_DB_2, pval_DB_2 = spearmanr(D_2, B_2, nan_policy= 'omit')
rho_DT_2, pval_DT_2 = spearmanr(D_2, T_2, nan_policy= 'omit')
rho_DL_2, pval_DL_2 = spearmanr(D_2, L_2, nan_policy= 'omit')
rho_LS_2, pval_LS_2 = spearmanr(L_2, -S_2, nan_policy= 'omit')
rho_LB_2, pval_LB_2 = spearmanr(L_2, B_2, nan_policy= 'omit')
rho_LT_2, pval_LT_2 = spearmanr(L_2, T_2, nan_policy= 'omit')
rho_TS_2, pval_TS_2 = spearmanr(T_2, -S_2, nan_policy= 'omit')
rho_TB_2, pval_TB_2 = spearmanr(T_2, B_2, nan_policy= 'omit')
rho_BS_2, pval_BS_2 = spearmanr(B_2, -S_2, nan_policy= 'omit')



X = np.array([0.1, 0.3, 0.5, 0.7, 1, 1.3, 1.5, 1.7, 2])
Y_DB = np.array([rho_DB_01, rho_DB_03, rho_DB_05, rho_DB_07, rho_DB_1, rho_DB_13, rho_DB_15, rho_DB_17, rho_DB_2])
Y_DS = np.array([rho_DS_01, rho_DS_03, rho_DS_05, rho_DS_07, rho_DS_1, rho_DS_13, rho_DS_15, rho_DS_17, rho_DS_2])
Y_DT = np.array([rho_DT_01, rho_DT_03, rho_DT_05, rho_DT_07, rho_DT_1, rho_DT_13, rho_DT_15, rho_DT_17, rho_DT_2])
Y_DL = np.array([rho_DL_01, rho_DL_03, rho_DL_05, rho_DL_07, rho_DL_1, rho_DL_13, rho_DL_15, rho_DL_17, rho_DL_2])
#Y_DB = np.array([rho_DB_01, rho_DB_03, rho_DB_05, rho_DB_07, rho_DB_1, rho_DB_13, rho_DB_15, rho_DB_17, rho_DB_2])
Y_LS = np.array([rho_LS_01, rho_LS_03, rho_LS_05, rho_LS_07, rho_LS_1, rho_LS_13, rho_LS_15, rho_LS_17, rho_LS_2])
Y_LB = np.array([rho_LB_01, rho_LB_03, rho_LB_05, rho_LB_07, rho_LB_1, rho_LB_13, rho_LB_15, rho_LB_17, rho_LB_2])
Y_LT = np.array([rho_LT_01, rho_LT_03, rho_LT_05, rho_LT_07, rho_LT_1, rho_LT_13, rho_LT_15, rho_LT_17, rho_LT_2])
Y_TS = np.array([rho_TS_01, rho_TS_03, rho_TS_05, rho_TS_07, rho_TS_1, rho_TS_13, rho_TS_15, rho_TS_17, rho_TS_2])
Y_TB = np.array([rho_TB_01, rho_TB_03, rho_TB_05, rho_TB_07, rho_TB_1, rho_TB_13, rho_TB_15, rho_TB_17, rho_TB_2])
Y_BS = np.array([rho_BS_01, rho_BS_03, rho_BS_05, rho_BS_07, rho_BS_1, rho_BS_13, rho_BS_15, rho_BS_17, rho_BS_2])



plotDB = plt.plot(X, Y_DB)
plotDS = plt.plot(X, Y_DS)
plotDT = plt.plot(X, Y_DT)
plotDL = plt.plot(X, Y_DL)
plotLS = plt.plot(X, Y_LS)
plotLB = plt.plot(X, Y_LB)
plotLT = plt.plot(X, Y_LT)
plotTS = plt.plot(X, Y_TS)
plotTB = plt.plot(X, Y_TB)
plotBS = plt.plot(X, Y_BS)


"""
print("Spearman correlation (rho):", rho_DS)
print("p-value:", pval_DS)
print("Spearman correlation (rho):", rho_DB)
print("p-value:", pval_DB)
print("Spearman correlation (rho):", rho_DT)
print("p-value:", pval_DT)
print("Spearman correlation (rho):", rho_DL)
print("p-value:", pval_DL)
print("Spearman correlation (rho):", rho_LS)
print("p-value:", pval_LS)
print("Spearman correlation (rho):", rho_LB)
print("p-value:", pval_LB)
print("Spearman correlation (rho):", rho_LT)
print("p-value:", pval_LT)
print("Spearman correlation (rho):", rho_TS)
print("p-value:", pval_TS)
print("Spearman correlation (rho):", rho_TB)
print("p-value:", pval_TB)
print("Spearman correlation (rho):", rho_BS)
print("p-value:", pval_BS)
"""



row_labels = ["Link density", "Mean trophic level", "Biomass", "Stability"]
col_labels = ["Species richness", "Link density", "Mean trophic level", "Biomass"]

pair_data = {
    ("Link density", "Species richness"): Y_DL,
    ("Mean trophic level", "Species richness"): Y_DT,
    ("Mean trophic level", "Link density"): Y_LT,
    ("Biomass", "Species richness"): Y_DB,
    ("Biomass", "Link density"): Y_LB,
    ("Biomass", "Mean trophic level"): Y_TB,
    ("Stability", "Species richness"): Y_DS,
    ("Stability", "Link density"): Y_LS,
    ("Stability", "Mean trophic level"): Y_TS,
    ("Stability", "Biomass"): Y_BS,
}

n = 4
fig, axes = plt.subplots(n, n, figsize=(15, 15))

for r in range(n):
    for c in range(n):
        ax = axes[r, c]
        row_var, col_var = row_labels[r], col_labels[c]

        if (row_var, col_var) in pair_data:
            ax.plot(X, pair_data[(row_var, col_var)])
            ax.set_ylim(-1, 1)
            ax.set_yticks([-1, -0.5, 0, 0.5, 1])
            ax.set_xlim(0, 2)
            ax.set_xticks([0.1, 0.5, 1, 1.5, 2])

            # is this the lowest plot in its column / leftmost plot in its row?
            is_bottom = not any((row_labels[rr], col_var) in pair_data for rr in range(r + 1, n))
            is_left = not any((row_var, col_labels[cc]) in pair_data for cc in range(c))

            # ticks always stay; numbers only on bottom and left plots
            ax.tick_params(axis="x", labelbottom=is_bottom)
            ax.tick_params(axis="y", labelleft=is_left)

            if is_bottom:
                ax.set_xlabel(col_var, fontsize=18)
            if is_left:
                ax.set_ylabel(row_var, fontsize=18)
        else:
            ax.axis("off")
            
            

# one shared label for the whole figure
fig.text(0.5, 0.02, "Intraspecific competition (d)", ha="center", fontsize=24)
fig.text(0.02, 0.5, "Correlations (ρ)", va="center", rotation="vertical", fontsize=24)

plt.tight_layout(rect=[0.04, 0.04, 1, 1])  # leave room for the shared labels
plt.show()



