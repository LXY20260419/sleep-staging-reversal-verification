"""Offline arithmetic checks for the review bundle. No dependencies outside Python 3.10+."""
import csv, json, math, random
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from statistics import mean
from calculator import audit

if not __debug__: raise RuntimeError("Run without -O")
base=Path(__file__).resolve().parent
def load(name):return json.loads((base/name).read_bytes())
def rows(name):
    with (base/name).open(newline="") as f:yield from csv.DictReader(f)
def parts(n,p="0"):
    if len(p)==n:yield p
    else:
        for i in range(int(max(p))+2):yield from parts(n,p+str(i))
pats=list(parts(4))
pairs=list(combinations(range(4),2))
states=[''.join(z) for z in product('01234',repeat=4)]
cols={s:[25*k+5*int(s[i])+int(s[j]) for k,(i,j) in enumerate(pairs)] for s in states}
fields='N AB AX AY BX BY XY'.split()
def aligned(s):return int(s[0]==s[2]!=s[1]==s[3])
def check_hist(q):
    assert set(q)<=set(pats) and all(type(w)==int and w>=0 for w in q.values())
    return [sum(q.values())]+[sum(w for s,w in q.items() if s[i]==s[j]) for i,j in pairs]
def check_case(c,vec,g):
    n,ab,ax,ay,bx,by,xy=vec
    t=min(ax-bx,by-ay)
    assert 0<t==c['threshold'] and g==c['observed']
    b=c['matrices']
    assert len(b)==150 and all(sum(b[i:i+25])==n for i in range(0,150,25))
    assert [sum(b[i:i+25:6]) for i in range(0,150,25)]==vec[1:]
    for twin in c['twins']:assert check_hist(twin)==vec
    a=sorted(q.get('0101',0) for q in c['twins'])
    assert a[0]<t<=a[1]
    ends=[]
    for idx,(k,sign) in enumerate([('min',1),('max',-1)]):
        w=c[k]['witness']
        rebuilt=[0]*150
        for s,j in w.items():
            assert type(j)==int and j>=0
            for i in cols[s]:rebuilt[i]+=j
        assert rebuilt==b
        dual={int(i):Q(x) for i,x in c[k]['dual'].items()}
        assert all(0<=i<150 for i in dual)
        for s in states:assert sum(dual.get(i,0) for i in cols[s])<=sign*aligned(s)
        limit=sum(b[i]*x for i,x in dual.items())
        value=sum(j*aligned(s) for s,j in w.items())
        assert math.ceil(limit)==sign*value and Q(c['lp_outer'][idx])==sign*limit
        ends.append(value)
    assert ends==c['integer_witnesses'] and ends[0]<=g<=ends[1]
    label='excluded' if ends[0]>=t else 'guaranteed' if ends[1]<t else 'ambiguous'
    assert label==c['status']
    return label

def study():
    certs=load('certificates.json')
    sn=[859,707,769,738,756,747,824]
    assert audit(sn)['u']==(0,13)
    assert check_case(certs.pop('SN1'),sn,12)=='ambiguous'
    print('SN1: t=9, six totals 0..13, matrices 8..12, observed 12')
    rates=defaultdict(list); margins=defaultdict(lambda:defaultdict(list))
    rev=defaultdict(set); persistent=defaultdict(set); outcomes=Counter(); matrix=Counter()
    strata=Counter(); sens=Counter(); cases=[]; initial=Counter()
    for r in rows('counts.csv'):
        mode,key,p=r['mode'],r['key'],r['cluster']
        vec=[int(r[x]) for x in fields]
        n,ab,ax,ay,bx,by,xy=vec
        u,v=int(r['U']),int(r['V'])
        dx,dy=ax-bx,ay-by
        switched=dx*dy<0
        if mode=='primary':
            rates[p].append(int(switched))
            for j,d in zip(r['pair'].split(':'),(dx,dy)):margins[j][p].append(100*d/n)
        if not switched:continue
        rev[mode].add(key)
        if dx<0:vec=[n,ab,ay,ax,by,bx,xy];g,h,a,b=v,u,dy,-dx
        else:g,h,a,b=u,v,dx,-dy
        t,T=sorted([a,b])
        if g<t:persistent[mode].add(key)
        if mode!='primary':continue
        assert g<n and certs[key]['flip']==(dx<0)
        label=check_case(certs[key],vec,g)
        matrix[label]+=1
        if g<t:out='original'
        elif g==t or g==T:out='tie'
        elif g>T:out='opposite'
        else:out='same'
        outcomes[out]+=1
        sens[g<t,g-h<t]+=1
        strata[r['session'],r['pair'],int(dx>0),int(g<t)]+=1
        cases.append([key,int(dx<0),a,b,t,g,h,a-g,g-b,out,*certs[key]['lp_outer'],*certs[key]['integer_witnesses'],label])
        if 100*t>=n:initial[label,g<t]+=1
    assert set(certs)==rev['primary']
    assert outcomes==dict(original=5,opposite=24,same=30,tie=2)
    assert matrix==dict(excluded=29,guaranteed=1,ambiguous=31)
    assert sens=={(True,True):5,(False,True):10,(False,False):46}
    assert len(persistent['matched'])==1 and persistent['matched']<=persistent['primary']
    assert len(rev['matched']&rev['primary'])==40
    assert sum(initial.values())==39 and sum(initial['ambiguous',i] for i in [True,False])==24
    assert sum(len(x) for x in rates.values())==171
    # Sorted participant summaries; finite random sequences depend on order. The
    # original bootstrap retained lexical source order; use permutation-free means here.
    rates=[mean(rr) for rr in rates.values()]
    assert abs(mean(rates)-13/36)<1e-10
    print('Matrix:',dict(matrix),'observed:',dict(outcomes),'symmetric:',dict(sens))
    print('Primary: 61 / 171, equal-person %',100*mean(rates))
    print('Overall margins:',[round(mean(mean(x) for x in margins[j].values()),2) for j in '123'])
    print('Initial >=1 pp:',dict(initial),'strata:',sorted(strata.items()))
    print('Persistent residual margins:',[r[7:9] for r in cases if r[9]=='original'])
    print('Swapped:',sum(r[1] for r in cases))
    return cases

def trios():
    counts=Counter()
    for row in rows('trios.csv'):
        vec=[int(row[x]) for x in fields]
        n,ab,ax,ay,bx,by,xy=vec
        t=min(ax-bx,by-ay)
        assert 0<t==int(row['strict_threshold'])
        val=[]
        for f in ['observed_pattern_counts','alternative_pattern_counts']:
            q=dict(zip(pats,map(int,row[f].split(',')),strict=True))
            assert check_hist(q)==vec
            val.append(q['0101'])
        assert val[0]==int(row['observed_U']) and val[1]<t<=val[0]
        counts[row['night']]+=1
    assert list(counts.values())==[9,149,148,122,136]
    print('Trio splits with two feasible decisions:',sum(counts.values()))

def parity():
    e,o=[[s for s in map(''.join,product('01',repeat=4)) if s.count('1')%2==k]+['0102','0121'] for k in (0,1)]
    for i in range(4):
        assert Counter(s[:i]+s[i+1:] for s in e)==Counter(s[:i]+s[i+1:] for s in o)
    assert [sum(map(aligned,h)) for h in (e,o)]==[2,0]
    for h in (e,o):
        ab,ax,ay,bx,by,xy=[sum(s[i]==s[j] for s in h) for i,j in pairs]
        assert (ax-bx,ay-by)==(1,-1)
    assert audit([3,1,2,0,1,1,1])['u']==(Q(1,2),1)
    print('Parity example and three-row integer boundary: OK')

if __name__=='__main__':
    from historical import verify
    parity();trios();study();verify()
    print('PASS')
