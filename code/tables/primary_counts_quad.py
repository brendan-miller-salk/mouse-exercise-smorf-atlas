import sys, re
from pathlib import Path
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents if (p / "repo_paths.py").is_file())))
import repo_paths as rp  # noqa: E402
src = rp.fig_script("figure4").read_text()
cut = src.index("# Exercise-hit flags")
g = {"__file__": str(rp.fig_script("figure4").resolve()), "__name__": "prim"}
exec(compile(src[:cut], "figure4_head", "exec"), g)
smorf, contrast, PADJ, tissue_specific, SPEC_GROUPS = g["smorf"], g["contrast"], g["PADJ"], g["tissue_specific"], g["SPEC_GROUPS"]
comp_tok = g["comp_tok"]; spec_ids = g["spec_ids"]
prim_tok = smorf["primary_in"].fillna("").str.split(",").map(set)
musc_comp = smorf.index[comp_tok.map(lambda s: "muscle" in s)]
musc_prim = smorf.index[prim_tok.map(lambda s: "muscle" in s)]
print("muscle Comprehensive:", len(musc_comp), "| muscle Primary:", len(musc_prim))
for nm in ["Exercise_main", "Sex_main", "Time_main", "Sex_Exercise_Interaction", "Exercise_ZT_Interaction", "Sex_Exercise_Time_Interaction"]:
    r = contrast(nm); ok = r["padj"] < PADJ
    print(f"{nm:32s} Comprehensive {int(ok[r.index.isin(musc_comp)].sum()):5,}   Primary {int(ok[r.index.isin(musc_prim)].sum()):5,}   (Primary tested {int(r.index.isin(musc_prim).sum()):,})")
runs, grp = SPEC_GROUPS["muscle"]
res_p, passed_p, hi_p = tissue_specific(musc_prim, grp)
print(f"muscle-specific: Comprehensive {len(spec_ids['muscle']):,} of 5,084 testable | Primary {len(hi_p):,} of {len(res_p):,} testable")
