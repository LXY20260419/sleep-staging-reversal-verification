"""Exact primal/dual checks, adapted from the project's statistical audit."""
from fractions import Fraction as F
from itertools import combinations, product
import math
from verify import aligned as u, pairs as PAIRS, parts, load

def patterns(n):return list(parts(n))

def svetnik():
    raw=load('svetnik.json')
    names=raw["order"]
    mat=raw["matrix_in_tenths"]
    def agreement(i,j):
        return mat[min(i,j)][max(i,j)]
    pairs=[(3,5),(3,2),(3,4),(5,2),(5,4),(2,4)]
    inp=[1000]+[agreement(i,j) for i,j in pairs]
    table=[]
    for ref in [0,1,2,4]:
        a,b=[F(agreement(ref,r),10) for r in [3,5]]
        ka,kb=[mat[max(ref,r)][min(ref,r)] for r in [3,5]]
        table.append([a,b,a-b,F(ka-kb,1000)])
    outcomes = {}
    patterns6=patterns(6)
    checks=raw["checks"]
    cells=list(combinations(range(6),2))
    for key,n,N,e in (("as_printed",164,164,0),("rounding",164,164,F(1,20)),
                      ("shared78",78,82,F(1,20)),("shared159",159,164,F(1,20))):
        bounds=[]
        targets={"total":100}
        columns={p:{"total"} for p in patterns6}
        for i,j in cells:
            mu=F(mat[i][j],10)
            lo=max(0,((mu-e)*N-(N-n)*100)/n)
            hi=min(100,(mu+e)*N/n)
            bounds.append((lo,hi))
            nm=names[i]+":"+names[j]
            t={nm:lo} if lo==hi else {nm+":lo":lo,nm+":hi":hi}
            targets.update(t)
            for p in patterns6:
                if p[i]==p[j]:
                    columns[p].update(t)
        def endpoints(i,j):
            return bounds[cells.index(tuple(sorted((i,j))))]
        def minus(x,y):
            return (x[0]-y[1],x[1]-y[0])
        d={j:minus(endpoints(3,j),endpoints(5,j)) for j in (0,2,4)}
        delta=minus(d[2],d[4])
        guarantee=max(0,math.ceil(n*(delta[0]+endpoints(3,5)[0]-100)/100))
        def objectives(s):
            _,_,x,a,y,b=s
            wx=(a==x)-(b==x)
            wy=(a==y)-(b==y)
            uv=int(a==x!=b==y)
            return uv,wx-uv,wy+uv,wx-wy-2*uv
        C=list(zip(*(objectives(s) for s in patterns6)))
        intervals=[]
        for fun,name in zip(C,['u','rX','rY','R']):
            cert=checks[key][name]
            pair=[]
            for direction,sign in [("min",-1),("max",1)]:
                point=cert[direction]
                witness={p:F(w) for p,w in point["witness_pct"].items()}
                assert set(witness)<=set(patterns6) and min(witness.values())>=0
                weights={name:F(w) for name,w in point["dual_for_max"].items()}
                assert set(weights)<=set(targets)
                for name,rhs in targets.items():
                    lhs=sum(w for p,w in witness.items() if name in columns[p])
                    if name.endswith(":lo"):
                        assert lhs>=rhs and weights.get(name,0)<=0
                    elif name.endswith(":hi"):
                        assert lhs<=rhs and weights.get(name,0)>=0
                    else:
                        assert lhs==rhs
                assert all(sum(weights.get(k,0) for k in columns[p])>=sign*int(c) for p,c in zip(patterns6,fun))
                val=sum(witness.get(p,0)*int(c) for p,c in zip(patterns6,fun))
                assert val==F(point["value"])==sign*sum(x*targets[nm] for nm,x in weights.items())
                pair.append(val)
            intervals.extend(pair)
        outcomes[key]=dict(ends=intervals,dx=d[2][0],dy=d[4][1],manual=d[0],k=guarantee)
    return table,inp,outcomes,len(patterns6),raw["sample"]

def choo():
    package=load('choo.json')
    matrices,panelB,panelC=(package[k] for k in ['pairs','extra_B','extra_C'])
    order=["A","E2","R","E1"]
    original=package['integer']
    extra=package['eight']
    axes={key:tuple(order.index(k) for k in key.split(",")) for key in matrices}
    n=sum(map(sum,matrices["E1,E2"]))
    marg={}
    indices={}
    diag={}
    for pair,(i,j) in axes.items():
        mat=matrices[pair]
        assert sum(map(sum,mat))==n
        for stream,ls in [(i,mat),(j,zip(*mat))]:
            vals=list(map(sum,ls))
            assert marg.setdefault(stream,vals)==vals
        diag[tuple(sorted((i,j)))]=sum(mat[r][r] for r in range(5))
        indices[pair]=i,j
    xx=[n]+[diag[ij] for ij in PAIRS]
    diagonal=[matrices["E1,E2"][k][k] for k in range(5)]
    common=list(map(sum,panelC))
    assert common==list(map(sum,zip(*panelB))) and common[1:]==diagonal[1:]
    reduced=sum(diagonal)-sum(common)
    bases={"N":n}
    for i,w in enumerate(order):
        for j in range(4):
            bases[f"{w}:{j}"]=marg[i][j]
    for label,tab in matrices.items():
        for i,j in product(range(4),repeat=2):
            bases[f"{label}:{i}{j}"]=tab[i][j]
    rhs=dict(bases,omitted=reduced)
    for a,b in product(range(4),range(5)):
        rhs[f"0:{b}:{a}"]=panelB[a][b]
        rhs[f"2:{b}:{a}"]=panelC[b][a]
    def entries(s,additional):
        omit=s.startswith("omit:")
        a,b,x,y=word=s[-4:]
        feats=["N"]+[f"{name}:{q}" for name,q in zip(order,word) if q!="4"]
        feats.extend(f"{label}:{word[i]}{word[j]}" for label,(i,j) in axes.items() if "4" not in (word[i],word[j]))
        if additional and omit:
            feats.append("omitted")
        elif additional and b==y:
            if a!="4":
                feats.append(f"0:{b}:{a}")
            if x!="4":
                feats.append(f"2:{b}:{x}")
        return feats
    data={}
    for additional in (False,True):
        states=["".join(q) for q in product("01234",repeat=4)]
        if additional:
            states += ["omit:"+q for q in states if q[1]==q[3]=="0"]
        features={s:entries(s,additional) for s in states}
        constants=rhs if additional else bases
        ends=[]
        for k,sign in [("min",-1),("max",1)]:
            cert=extra[k] if additional else package["six"][k]
            hist=cert["primal"] if additional else original[k]
            q={s:int(x) for s,x in hist.items()}
            assert all(F(hist[s])==x>0 for s,x in q.items()) and set(q)<=set(states)
            assert sum(q.values())==n
            for label,(i,j) in axes.items():
                tab=[[0]*5 for _ in range(5)]
                for s,w in q.items():
                    tab[int(s[-4+i])][int(s[-4+j])]+=w
                assert tab==matrices[label]
            if additional:
                bc,cc=([[0]*5 for _ in range(5)] for _ in range(2))
                for s,w in q.items():
                    if len(s)==4 and s[1]==s[3]:
                        a,b,x,y=map(int,s)
                        bc[a][b]+=w
                        cc[b][x]+=w
                assert bc==panelB and cc==panelC and sum(w for s,w in q.items() if len(s)>4)==reduced
            dual={s:F(y) for s,y in cert["dual"].items()}
            assert set(dual)<=set(constants)
            assert all(sum(dual.get(j,0) for j in feats)>=sign*u(s[-4:]) for s,feats in features.items())
            value=sum(w*u(s[-4:]) for s,w in q.items())
            assert value==F(cert["value"])==sign*sum(constants[j]*y for j,y in dual.items())
            ends.append(value)
        data[additional]=ends
    return xx,diagonal,common,data,len(bases)

def verify():
    table,inp,outcomes,n,_=svetnik()
    assert n==203 and inp==[1000,716,898,718,772,985,777]
    for name,x in outcomes.items():
        print(name, 'u, rX, rY, R:', [round(float(a),5) for a in x['ends']])
    counts,diag,shared,ends,size=choo()
    assert counts==[87531,69670,77371,69667,68636,68525,71948]
    assert ends=={False:[789,7101],True:[1717,5931]} and size==113
    assert sum(diag)-sum(shared)==301
    print('Choo: six and eight panels:',ends)
