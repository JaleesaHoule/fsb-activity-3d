"""Pull real FlyWire connectivity among the FSB/PFN columnar neurons and
aggregate to a signed subtype x subtype weight matrix for the GUI's bump model.

Needs VPN + ~/flywire.secret (CAVE access). Writes data/conn_embed.json:
  { subtypes:[...], family:[...per subtype], counts:{...}, W:[[...]] }
W[i][j] = signed synaptic weight from subtype j (pre) -> subtype i (post),
sign from presynaptic predicted transmitter (ACh=+, GABA/Glu=-).
"""
import json, os, re
import numpy as np
import pandas as pd
from fafbseg import flywire

DATA=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data')
with open(os.path.expanduser('~/flywire.secret')) as f:
    flywire.set_chunkedgraph_secret(f.read().strip(), overwrite=True)

lay=json.load(open(os.path.join(DATA,'fsb_layout.json')))
neurons=lay['neurons']
ids=[int(n['id']) for n in neurons]
id2raw={int(n['id']):n['type'] for n in neurons}
id2fam={int(n['id']):n['family'] for n in neurons}

FAMKEY={'PFN':'PFN','hDelta':'hΔ','vDelta':'vΔ','FC':'FC','PFR':'PFR','PFG':'PFG','PFL':'PFL'}
def subtype(raw, fam):
    t=raw.split(',')[0]              # "FC1A,FC1B" -> "FC1A"
    if fam=='FC':
        m=re.match(r'FC(\d)', t);  return 'FC'+(m.group(1) if m else '?')
    if fam=='PFN':
        m=re.match(r'(PFN[a-z])', t); return m.group(1) if m else 'PFN?'
    if fam=='hDelta':
        m=re.match(r'hDelta([A-M])', t); return 'hΔ'+(m.group(1) if m else '?')
    if fam=='vDelta':
        m=re.match(r'vDelta([A-M])', t); return 'vΔ'+(m.group(1) if m else '?')
    if fam=='PFL':
        m=re.match(r'PFL(\d)', t); return 'PFL'+(m.group(1) if m else '?')
    return FAMKEY.get(fam,fam)

id2st={i:subtype(id2raw[i], id2fam[i]) for i in ids}

# transmitter sign per neuron (from annotation top_nt; cheap, no extra CAVE)
print("fetching annotations for NT...")
ann=flywire.search_annotations(ids)
NTSIGN={'acetylcholine':1,'gaba':-1,'glutamate':-1}
id2sign={}
if 'top_nt' in ann.columns:
    for _,r in ann.iterrows():
        try: rid=int(r['root_id'])
        except Exception: continue
        id2sign[rid]=NTSIGN.get(str(r.get('top_nt')).lower(),1)
# default excitatory (CX columnar are largely cholinergic)
for i in ids: id2sign.setdefault(i,1)

print(f"pulling connectivity among {len(ids)} neurons (this can take a few min)...")
conn=flywire.get_connectivity(ids, upstream=True, downstream=True, materialization='auto')
idset=set(ids)
conn=conn[conn['pre'].isin(idset) & conn['post'].isin(idset)].copy()
print(f"  {len(conn)} induced edges")

# aggregate to subtype x subtype signed weights
subs=sorted(set(id2st.values()), key=lambda s:( ['PFN','hΔ','vΔ','FC','PFR','PFG','PFL'].index(next(k for k in ['PFN','hΔ','vΔ','FC','PFR','PFG','PFL'] if s.startswith(k) or (k=='hΔ' and s.startswith('hΔ')) or (k=='vΔ' and s.startswith('vΔ')) ) ), s))
sidx={s:k for k,s in enumerate(subs)}
W=np.zeros((len(subs),len(subs)))
for _,e in conn.iterrows():
    pre=int(e['pre']); post=int(e['post'])
    i=sidx[id2st[post]]; j=sidx[id2st[pre]]
    W[i,j]+= id2sign.get(pre,1)*float(e['weight'])

# family per subtype + counts
def famOf(s):
    for k in ['PFN','hΔ','vΔ','FC','PFR','PFG','PFL']:
        if s.startswith(k): return k
    return '?'
fam=[famOf(s) for s in subs]
from collections import Counter
cnt=Counter(id2st.values())

out={'subtypes':subs,'family':fam,'counts':{s:cnt[s] for s in subs},
     'W':[[round(x,2) for x in row] for row in W.tolist()]}
json.dump(out, open(os.path.join(DATA,'conn_embed.json'),'w'), separators=(',',':'))
print("subtypes:", subs)
print("wrote conn_embed.json  shape", W.shape,
      " nonzero", int((W!=0).sum()), " |W| range", round(float(np.abs(W).max()),1))
