"""Regenerate schematic illustrations for the cookbook model index."""
from math import exp, log
from pathlib import Path

import numpy as np

assets = Path(__file__).resolve().parents[1] / "assets"


def normal(x,m,s):
    return exp(-((x-m)/s)**2/2)/s
def lognormal(x,m,s):
    return exp(-((log(x)-m)/s)**2/2)/(x*s) if x>0 else 0
models = {
 "normal-mixture":([lambda x:.53*normal(x,.32,.11), lambda x:.47*normal(x,.72,.075)],"#237166","#bd7351"),
 "hidden-subgroup":([lambda x:.89*normal(x,.43,.12),lambda x:.11*normal(x,.68,.13)],"#27645d","#be7b44"),
 "log-normal":([lambda x:lognormal(x,-.86,.47),lambda x:lognormal(x,-.63,.47)],"#986036","#b9905a"),
 "variance-qtl":([lambda x:normal(x,.50,.092),lambda x:normal(x,.5,.19)],"#695c8c","#9a88a5"),
 "hurdle":([lambda x:lognormal(x,-.62,.35)],"#946640","#9b663f"),
 "tobit":([lambda x:normal(x,.45,.18) if x>.26 else 0], "#476f8c","#7a98a6"),
 "dominance":([lambda x:normal(x,.42,.12),lambda x:normal(x,.45,.12),lambda x:normal(x,.68,.12)],"#396255","#b27650"),
 "generic":([lambda x:normal(x,.5,.17)],"#466d64","#748b77")}
for name,(functions,c1,c2) in models.items():
    ys=np.array([[f(x) for x in np.linspace(.001,1,200)] for f in functions])
    maxy=ys.max()
    outer=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 340 116" fill="none">']
    for v in [35,58,81,104]:
        outer.append(f'<path d="M8 {v}H332" stroke="{c1}" stroke-opacity=".11" stroke-dasharray="2 3"/>')
    for k,vals in enumerate(ys):
        clr=([c1,c2,"#927c56"])[k]
        points=[(8+324*j/(len(vals)-1),102-77*val/maxy) for j,val in enumerate(vals)]
        line="M"+" L".join(f"{v:.1f},{w:.1f}" for v,w in points)
        outer.append(f'<path d="{line} L332 102H8Z" fill="{clr}" fill-opacity=".10"/><path d="{line}" stroke="{clr}" stroke-width="2.3" stroke-linecap="round"/>')
    if name in ("hurdle","tobit"):
        xpos = 12 if name=="hurdle" else 8+324*.26
        outer.append(f'<path d="M{xpos} 102 V28" stroke="{c2}" stroke-width="4"/><circle cx="{xpos}" cy="28" r="3.5" fill="{c2}"/>')
    outer.append('</svg>')
    (assets / (name+'-thumb.svg')).write_text("".join(outer))
