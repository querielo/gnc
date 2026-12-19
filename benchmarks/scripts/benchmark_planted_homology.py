#!/usr/bin/env python3
"""Synthetic planted coordinate truth, independent of the GNC parser.
This tests coverage recall, spurious common-core coordinates and conditional
identity discrepancy, not biological ANI accuracy on real genomes.
"""
import argparse,csv,json,random,subprocess,tempfile
from pathlib import Path
from benchmark_attack import sha
DNA="ACGT";COMP=str.maketrans(DNA,"TGCA")
def run(b,out):
    rng=random.Random(38491);L=120000;root="".join(rng.choices(DNA,k=L))
    records=[("root",root)];truth=[dict(enumerate(root))]
    for i in range(1,6):
        x=list(root)
        for q in rng.sample(range(L),L//200):x[q]=rng.choice(DNA.replace(x[q],""))
        # Explicit coordinate trace independent of parsing: delete a 2-kb block,
        # reverse orientation of a disjoint 10-kb block, insert novel 1-kb.
        lo=5000+3000*i; hi=lo+2000;rv=60000+i*1500; re=rv+10000
        tr={j:a for j,a in enumerate(x) if not lo<=j<hi}
        outseq="".join(x[:lo]+x[hi:rv])+"".join(x[rv:re]).translate(COMP)[::-1]+"".join(x[re:])
        pos=30000+i*37;outseq=outseq[:pos]+"".join(rng.choices(DNA,k=1000))+outseq[pos:]
        records.append((f"desc{i}",outseq));truth.append(tr)
    cases=[("related_indel_rc",records,truth),
           ("short_fragment",[records[0],("fragment",root[:100])],[truth[0],dict(enumerate(root[:100]))]),
           ("unrelated",[records[0],("random","".join(rng.choices(DNA,k=L+1)))],[truth[0],{}])]
    results=[]
    def call(*args):return subprocess.check_output([str(b),*map(str,args)],text=True)
    with tempfile.TemporaryDirectory() as td:
        w=Path(td)
        for name,recs,maps in cases:
            f=w/"f.fa";a=w/"a.gnc";p=w/"pairs.tsv";m=w/"ani.tsv";c=w/"core.tsv"
            f.write_text("".join(f">{name}\n{seq}\n" for name,seq in recs))
            call("c","--max","--no-panel",f,a)
            summary=json.loads(call("ani",a,"--pair-coverage",p,"--out",m))
            cov=json.loads(call("coverage",a,"--out",c))
            observed=set()
            for row in list(csv.reader(c.open(),delimiter="\t"))[1:]:observed.update(range(*map(int,row)))
            planted=set.intersection(*(set(z) for z in maps))
            pred=0;truth_count=0;common=0;errors=[];pair_rows=[]
            rows=list(csv.DictReader(p.open(),delimiter="\t"));mat=[r[1:] for r in list(csv.reader(m.open(),delimiter="\t"))[1:]]
            n=0
            for i in range(len(recs)):
                for j in range(i+1,len(recs)):
                    z=maps[i].keys()&maps[j].keys()
                    ct=len(z);dt=sum(maps[i][q]!=maps[j][q] for q in z)
                    true_ani=100*(1-dt/ct) if ct else None
                    valid=ct>0 and ct/max(len(recs[i][1]),len(recs[j][1]))>=.1
                    pred_valid=int(rows[n]["defined"])==1
                    pred+=pred_valid;truth_count+=valid;common+=pred_valid and valid
                    value=None if mat[i][j]=="NA" else float(mat[i][j])
                    err=abs(true_ani-value) if value is not None and true_ani is not None else None
                    if err is not None:errors.append(err)
                    pair_rows.append(dict(i=i,j=j,planted_bp=ct,reported_bp=int(rows[n]["callable_bp"]),planted_gate=valid,reported_gate=pred_valid,planted_ani=true_ani,reported_ani=value,abs_error=err))
                    n+=1
            r=dict(name=name,input_sha256=sha(f),archive_sha256=sha(a),records=len(recs),planted_common_bp=len(planted),reported_common_bp=len(observed),true_positive_core_bp=len(planted&observed),false_positive_core_bp=len(observed-planted),core_recall=len(planted&observed)/len(planted) if planted else None,core_precision=len(planted&observed)/len(observed) if observed else None,planted_defined=truth_count,reported_defined=pred,both_defined=common,mean_abs_ani_pp=sum(errors)/len(errors) if errors else None,max_abs_ani_pp=max(errors) if errors else None,pairs=pair_rows)
            assert cov["callable_bp"]==len(observed)
            print({k:v for k,v in r.items() if k!="pairs"},flush=True);results.append(r)
    out.mkdir(parents=True,exist_ok=True)
    (out/"planted_homology.json").write_text(json.dumps(results,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--bin",type=Path,required=True);p.add_argument("--out-dir",type=Path,required=True);a=p.parse_args();run(a.bin.resolve(),a.out_dir)
