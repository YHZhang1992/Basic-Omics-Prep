# Infer diploid genotypes and call variants at fictional positions from simulated counts.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: python examples/atlas/genotype_likelihoods.py
# Requires: Python standard library.

# Educational likelihood model on simulated allele counts for one diploid sample.
# No real sequences, read alignment or experimental inputs are needed.
from pathlib import Path
import csv
import math
import random

out = Path("atlas_genotype_likelihoods")
out.mkdir(exist_ok=True)
rng = random.Random(1729)
labels = ["0/0","0/1","1/1"]
rates = [.01,.5,.99]
def call(depth, alt):
    # Common binomial coefficient cancels in the likelihood ratio.
    ll = [alt*math.log(p) + (depth-alt)*math.log1p(-p) for p in rates]
    best = max(ll)
    weights = [math.exp(v-best) for v in ll]
    idx = ll.index(best)
    confidence = weights[idx]/sum(weights)  # equal prior weights
    return labels[idx] if confidence >= .99 else "./.",confidence

rows = []
for i in range(120):
    geno = rng.choices([0,1,2], weights=[.6,.3,.1])[0]
    depth = rng.randint(2,50)
    alt = sum(rng.random() < rates[geno] for _ in range(depth))
    pred,prob = call(depth,alt)
    rows.append([i,depth,alt,labels[geno],pred,prob])
assert call(0,0)[0] == "./." and call(40,20)[0] == "0/1"
variants = [r for r in rows if r[4] in ("0/1","1/1")]
for name,data in [("sites",rows),("variants",variants)]:
    with (out/f"{name}.csv").open("w",newline="") as f:
        w = csv.writer(f)
        w.writerow(["site","depth","alternate_count","truth","call","max_probability"])
        w.writerows(data)
called = [r for r in rows if r[4] != "./."]
print("Called",len(called),"variants",len(variants),
      "accuracy among calls",sum(r[3]==r[4] for r in called)/len(called))

