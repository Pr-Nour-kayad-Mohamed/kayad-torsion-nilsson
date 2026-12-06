import csv, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
rows=list(csv.DictReader(open("mu_sweep_pvalues.csv"))); col={"E1":"tab:blue","E2":"tab:orange","NEAR":"tab:green"}
fig,ax=plt.subplots(1,2,figsize=(11,4.2),sharey=True)
for key,a,title in (("p_beta1_E1_only",ax[0],"p(beta1), E1"),("p_rank_norm_torsion",ax[1],"p(reduced torsion, rank-norm)")):
    for r in col:
        for e in ("0.0","0.25"):
            pts=[(float(x["mu"]),float(x[key])) for x in rows if x["rule"]==r and x["eps"]==e and x[key]!=""]
            if pts: a.plot(*zip(*pts),marker="o" if e=="0.0" else "s",ls="-" if e=="0.0" else "--",color=col[r],label=f"{r}, eps={e}")
    a.axhline(0.05,color="k",ls=":"); a.axhline(0.05/30,color="r",ls=":"); a.set_title(title); a.set_xlabel("mu"); a.grid(alpha=.3); a.legend(fontsize=7)
ax[0].set_ylabel("p"); plt.tight_layout(); plt.savefig("pvalues_vs_mu.png",dpi=150)
