#!/usr/bin/env python3
"""Independent per-emitted-byte planted coordinate/strand truth, incl. ambiguous repeats.
No biological alignment claim: synthetic labelled ancestry need not be uniquely identifiable.
"""
import argparse,csv,hashlib,json,random,subprocess,tempfile
from collections import Counter
from pathlib import Path
DNA="ACGT";C=str.maketrans(DNA,"TGCA")
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rngdna(r,n):return "".join(r.choices(DNA,k=n))
def mutate(r, seq,rate):
    x=list(seq)
    for i in r.sample(range(len(x)),int(rate*len(x))):x[i]=r.choice(DNA.replace(x[i],""))
    return "".join(x)
def fixtures():
    for idx,kind in enumerate(("unique_indel_rc","segmental_duplications","near_paralogs","tandem_mobile_repeat","fragmented_assemblies","competing_blocks","divergence_ladder","complex_rearrangements")):
        r=random.Random(74155+idx);L=36000;root=rngdna(r,L)
        if kind=="segmental_duplications":
            root=root[:12000]+root[2000:8000]+root[18000:]
        elif kind=="near_paralogs":
            root=root[:12000]+mutate(r,root[2000:8000],.02)+root[18000:]
        elif kind=="tandem_mobile_repeat":
            motif=rngdna(r,31);mobile=rngdna(r,800)
            root=root[:4000]+(motif*130)[:4000]+root[8000:10000]+mobile*5+root[14000:]
        elif kind=="competing_blocks":
            block=rngdna(r,3000);root=root[:3000]+block+root[6000:13000]+block+root[16000:24000]+block+root[27000:]
        assert len(root)==L
        seqs=[root];truth=[[(i,1) for i in range(L)]]
        for j in range(1,5):
            seq=mutate(r,root,([.01,.05,.12,.25][j-1] if kind=="divergence_ladder" else .004))
            # edit operations over independently labelled emitted coordinates
            rec=list(zip(seq,truth[0]))
            def rc(x):return [(ch.translate(C),(p,-sigma) if p is not None else (None,0)) for ch,(p,sigma) in reversed(x)]
            if kind=="fragmented_assemblies":
                lo=j*1800;rec=rec[lo:lo+10000+j*3000]
                if j%2:rec=rc(rec)
            elif kind=="divergence_ladder":
                pass
            elif kind=="complex_rearrangements":
                part=[rec[:6000],rec[6000:12000],rec[12000:18000],rec[18000:24000],rec[24000:30000],rec[30000:]]
                rec=part[2]+rc(part[5])+part[0]+part[4]+part[2]+rc(part[1])
            else:
                lo=1000+j*300;del rec[lo:lo+500]
                start=16000+j*130;rec[start:start+3000]=rc(rec[start:start+3000])
                # Copy/duplicate a labelled sequence region, or insert novel bytes.
                pos=9000+j*71
                if kind in ("segmental_duplications","near_paralogs","tandem_mobile_repeat","competing_blocks"):
                    rec[pos:pos]=rec[2500:4000]
                else:rec[pos:pos]=[(ch,(None,0)) for ch in rngdna(r,1000)]
            seqs.append("".join(ch for ch,_ in rec));truth.append([m for _,m in rec])
        yield idx,kind,seqs,truth
def run(binary, out, encoding="structural"):
    def call(*args):return subprocess.check_output([str(binary),*map(str,args)],text=True)
    records=[];detail=[]
    with tempfile.TemporaryDirectory() as td:
        w=Path(td);f=w/"panel.fa";a=w/"panel.gnc";mapping=w/"mapping.tsv";dec=w/"decoded.fa"
        for idx,kind,seqs,truth in fixtures():
            f.write_text("".join(f">S{i}\n{x}\n" for i,x in enumerate(seqs)))
            if encoding != "structural":
                flags = ["--index"] if encoding == "indexed" else []
                call("pack", *flags, f, a)
                destination = w / kind
                call("unpack", a, destination)
                assert (destination / f.name).read_bytes() == f.read_bytes()
                call("coverage", "--zero-decode", a, "--provenance", mapping)
            else:
                call("c", "--max", "--no-panel", f, a)
                call("d", a, dec)
                assert [x for x in dec.read_text().splitlines() if not x.startswith(">")] == seqs
                call("coverage", a, "--provenance", mapping)
            pred=[[] for _ in seqs];symbol_checks=0
            for z in csv.DictReader(mapping.open(),delimiter="\t"):
                i=int(z["record_idx"]);lo=int(z["out_start"]);hi=int(z["out_end"])
                assert len(pred[i])==lo
                if z["root_first"]=="NA":pred[i].extend([(None,0)]*(hi-lo));continue
                q=int(z["root_first"]);step=int(z["step"]);strand=int(z["strand"]);x=int(z["xor_mask"])
                for j in range(hi-lo):
                    rootpos=q+j*step
                    pred[i].append((rootpos,strand))
                    expected=DNA[DNA.index(seqs[0][rootpos])^x^(3 if strand<0 else 0)]
                    assert expected==seqs[i][lo+j],(kind,i,lo+j,rootpos,strand,x,expected,seqs[i][lo+j])
                    symbol_checks+=1
            counters=Counter()
            for i in range(1,len(seqs)):
                assert len(pred[i])==len(truth[i])
                true_mult=Counter(p for p,_ in truth[i] if p is not None)
                pred_mult=Counter(p for p,_ in pred[i] if p is not None)
                c=Counter()
                for t,p in zip(truth[i],pred[i]):
                    tp,ts=t;pp,ps=p
                    c["true_anchored"]+=tp is not None;c["reported_anchored"]+=pp is not None
                    c["coordinate_correct"]+=tp is not None and pp==tp
                    c["coordinate_strand_correct"]+=tp is not None and p==t
                    c["true_unique"]+=tp is not None and true_mult[tp]==1
                    c["reported_unique"]+=pp is not None and pred_mult[pp]==1
                    c["unique_coordinate_strand_correct"]+=tp is not None and pp==tp and ps==ts and true_mult[tp]==1 and pred_mult[pp]==1
                counters.update(c);detail.append({"scenario":kind,"record":i,**dict(c)})
            c=counters
            def ratio(a,b):return c[a]/c[b] if c[b] else None
            row={"scenario":kind,"records":len(seqs),"root_bp":len(seqs[0]),**dict(c),
                 "mapping_precision":ratio("coordinate_strand_correct","reported_anchored"),
                 "mapping_recall":ratio("coordinate_strand_correct","true_anchored"),
                 "unique_precision":ratio("unique_coordinate_strand_correct","reported_unique"),
                 "unique_recall":ratio("unique_coordinate_strand_correct","true_unique"),
                 "decoded_symbol_checks":symbol_checks,"input_sha256":sha(f),"archive_sha256":sha(a)}
            records.append(row);print(row,flush=True)
    out.mkdir(parents=True,exist_ok=True)
    stem = "mapping_truth" if encoding == "structural" else encoding + "_truth"
    (out/(stem + ".json")).write_text(json.dumps({"binary_sha256":sha(binary),"results":records,"per_record":detail,"scope":"synthetic labelled coordinate and strand truth; identical repeats can have ambiguous biological correspondence"},indent=2))
    with (out/(stem + ".csv")).open("w") as f:
        writer=csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n");writer.writeheader();writer.writerows(records)
if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--bin", required=True, type=Path)
    p.add_argument("--out-dir", required=True, type=Path)
    p.add_argument("--encoding", choices=("structural", "pack", "indexed"), default="structural")
    args = p.parse_args()
    run(args.bin.resolve(), args.out_dir, args.encoding)
