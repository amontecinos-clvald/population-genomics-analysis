#!/usr/bin/env python3
"""Synthetic diploid population-genomics benchmark; no external biological inputs."""
import argparse,csv,hashlib,itertools,json,math,random,re,subprocess,tarfile,tempfile,time
from pathlib import Path
SEED=492781

def table(p,header,rows):
    with p.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)

def simulate(n=1500,per_pop=24,admixed=12):
    r=random.Random(SEED); samples=[]
    for k in range(3):
        for i in range(per_pop): samples.append((f'Sample_{len(samples)+1:03d}',f'POP_{chr(65+k)}',tuple(float(j==k) for j in range(3))))
    for i in range(admixed):
        q=.2+.6*i/max(1,admixed-1);samples.append((f'Sample_{len(samples)+1:03d}','ADMIXED',(q,1-q,0.)))
    sites=[]; genotypes=[[] for _ in samples]
    for i in range(n):
        # Independent loci with deliberately strong ancestry-informative variation.
        fav=i%3; p=[r.uniform(.05,.25) if j!=fav else r.uniform(.75,.95) for j in range(3)]
        g=[sum(r.random()<sum(q[j]*p[j] for j in range(3)) for _ in range(2)) for _,_,q in samples]
        if sum(g) in (0,2*len(g)): continue
        sites.append((f'SNP_{i+1:05d}',1+i//500,100+1000*(i%500)))
        for row,x in zip(genotypes,g):row.append(x)
    return samples,sites,genotypes

def stats(samples,sites,g):
    groups={p:[i for i,(_,pop,_) in enumerate(samples) if p==pop] for p in ('POP_A','POP_B','POP_C')}
    pi={}; freqs={}; h={}
    for p,idx in groups.items():
        n=2*len(idx); f=[sum(g[i][j] for i in idx)/n for j in range(len(sites))]; freqs[p]=f
        pi[p]=[2*x*(1-x)*n/(n-1) for x in f]; h[p]=sum(g[i][j]==1 for i in idx for j in range(len(sites)))/(len(idx)*len(sites))
    within=[(p,len(groups[p]),len(sites),sum(pi[p])/len(sites),h[p]) for p in groups]
    between=[]
    for a,b in itertools.combinations(groups,2):
        ds=[x*(1-y)+y*(1-x) for x,y in zip(freqs[a],freqs[b])]; d=sum(ds); num=d-(sum(pi[a])+sum(pi[b]))/2
        between.append((a,b,len(sites),d/len(sites),num/d if d else float('nan')))
    return within,between

R_CODE='''args <- commandArgs(trailingOnly=TRUE)
input <- read.delim(args[1],check.names=FALSE)
m <- as.matrix(input[,-c(1,2)])
p <- prcomp(m,center=TRUE,scale.=TRUE)
var <- 100*p$sdev^2/sum(p$sdev^2)
write.table(data.frame(sample=input$sample,population=input$population,p$x[,1:4,drop=FALSE]),file=file.path(args[2],"pca_scores.tsv"),sep="\\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(PC=seq_along(var),variance_pct=var),file=file.path(args[2],"pca_variance.tsv"),sep="\\t",quote=FALSE,row.names=FALSE)
svg(file.path(args[2],"pca.svg"),width=7,height=5)
cols <- c(POP_A="#236b8e",POP_B="#c47d35",POP_C="#38856a",ADMIXED="#777777")
plot(p$x[,1],p$x[,2],col=cols[input$population],pch=19,xlab=sprintf("PC1 (%.1f%%)",var[1]),ylab=sprintf("PC2 (%.1f%%)",var[2]),main="Synthetic population structure")
legend("topright",names(cols),col=cols,pch=19,bty="n")
dev.off()
'''

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--env-root',type=Path);p.add_argument('--out',type=Path);p.add_argument('--threads',type=int,default=4);p.add_argument('--self-test',action='store_true');a=p.parse_args()
    s,sites,g=simulate();within,between=stats(s,sites,g)
    assert len(s)==84 and all(len(x)==len(sites) for x in g) and all(0<=x<=2 for row in g for x in row)
    # Check the estimator analytically with opposing fixed alleles.
    ss=[('a','POP_A',(1,0,0)),('b','POP_B',(0,1,0)),('c','POP_C',(0,0,1))]
    assert stats(ss,[('s',1,1)],[[0],[2],[0]])[1][0][-1]==1
    if a.self_test:
        assert len(sites)==1500 and all(x[-1]>0 for x in between);print('PASS: deterministic simulation and differentiation checks');return
    if not a.env_root or not a.out or not 1<=a.threads<=8:p.error('Specify --env-root, --out, threads 1–8')
    a.out.mkdir(parents=True,exist_ok=True);w=Path(tempfile.mkdtemp(prefix='P09_synthetic_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=a.out.resolve()));ev=w/'evidence';ev.mkdir();status=[]
    def add(stage,state,note):status.append((stage,state,note));print(stage,state,note,flush=True)
    def run(stage,env,cmd):
        try:
            with (ev/(stage+'.log')).open('w') as log:
                rc=subprocess.run(['conda','run','--no-capture-output','-p',str(a.env_root.resolve()/env),*map(str,cmd)],cwd=w,stdout=log,stderr=subprocess.STDOUT,timeout=900).returncode
            add(stage,'PASS' if rc==0 else 'FAIL',f'Exit {rc}');return rc==0
        except (OSError,subprocess.TimeoutExpired) as e:add(stage,'FAIL',str(e));return False
    try:
        table(ev/'samples.tsv',['sample','population','true_A','true_B','true_C'],[(i,p,*q) for i,p,q in s]);table(ev/'within_population.tsv',['population','n_diploid','n_assayed_markers','pi_per_marker','observed_heterozygosity'],within);table(ev/'between_population.tsv',['population_1','population_2','n_markers','dxy_per_marker','hudson_fst_ratio_of_sums'],between)
        table(w/'genotypes.tsv',['sample','population',*[x[0] for x in sites]],[(i,p,*row) for (i,p,q),row in zip(s,g)])
        (w/'pca.R').write_text(R_CODE);add('simulation_and_statistics','PASS',f'{len(s)} diploids, {len(sites)} independent variable markers')
        run('PCA_R','R',['Rscript',w/'pca.R',w/'genotypes.tsv',ev])
        with (w/'synthetic.vcf').open('w') as f:
            f.write('##fileformat=VCFv4.2\n'+''.join(f'##contig=<ID={c},length=500000>\n' for c in sorted({x[1] for x in sites}))+'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(i for i,_,_ in s)+'\n')
            for j,(sid,c,pos) in enumerate(sites):f.write('\t'.join(map(str,[c,pos,sid,'A','G','.','PASS','.','GT',*[('0/0','0/1','1/1')[row[j]] for row in g]]))+'\n')
        if run('PLINK','plink',['plink','--vcf',w/'synthetic.vcf','--double-id','--make-bed','--out',w/'synthetic','--threads',a.threads,'--memory',1024]):
            fam=[x.split()[1] for x in (w/'synthetic.fam').read_text().splitlines()];truth={i:(p,q) for i,p,q in s};assert set(fam)==set(truth) and len(fam)==len(s)
            cv=[]
            for k in (2,3,4):
                if not run(f'ADMIXTURE_K{k}','admixture',['admixture','--cv=5','-s',str(SEED),'synthetic.bed',k,f'-j{a.threads}']):continue
                log=(ev/f'ADMIXTURE_K{k}.log').read_text(errors='replace');m=re.search(r'CV error \(K=\d+\):\s*([\d.eE+-]+)',log)
                if m:cv.append((k,float(m.group(1))))
                qfile=w/f'synthetic.{k}.Q'
                if not qfile.is_file():add(f'Q_K{k}','FAIL','Missing Q matrix');continue
                qmat=[list(map(float,x.split())) for x in qfile.read_text().splitlines()];assert len(qmat)==len(fam) and all(len(x)==k and abs(sum(x)-1)<1e-3 for x in qmat)
                table(ev/f'ancestry_K{k}.tsv',['sample','population',*[f'cluster_{j+1}' for j in range(k)]],[(i,truth[i][0],*q) for i,q in zip(fam,qmat)])
                if k==3:
                    perms=list(itertools.permutations(range(3)));perm=min(perms,key=lambda perm:sum((q[perm[j]]-truth[i][1][j])**2 for i,q in zip(fam,qmat) for j in range(3)));err=sum(abs(q[perm[j]]-truth[i][1][j]) for i,q in zip(fam,qmat) for j in range(3))/(3*len(fam));table(ev/'ancestry_truth_K3.tsv',['sample','population','true_A','true_B','true_C','inferred_A','inferred_B','inferred_C'],[(i,truth[i][0],*truth[i][1],*[q[j] for j in perm]) for i,q in zip(fam,qmat)]);table(ev/'ancestry_accuracy.tsv',['K','mean_absolute_ancestry_error'],[(3,err)])
            table(ev/'cv_errors.tsv',['K','CV_error'],cv)
        else:add('ADMIXTURE','SKIP','PLINK conversion failed')
    finally:
        table(ev/'stage_status.tsv',['stage','status','note'],status);(ev/'simulation.json').write_text(json.dumps({'seed':SEED,'n_samples':len(s),'n_markers':len(sites),'model':'independent ancestry-informative SNPs; diploid; no missing calls; not coalescent simulation','statistics':'pi and dxy conditional on ascertained polymorphic markers, not per genomic base; admixed samples excluded from population summaries'},indent=2)+'\n')
        arc=w.with_suffix('.tar.gz')
        with tarfile.open(arc,'w:gz') as t:t.add(ev,arcname='evidence')
        Path(str(arc)+'.sha256').write_text(hashlib.sha256(arc.read_bytes()).hexdigest()+'  '+arc.name+'\n');print(arc,flush=True)
if __name__=='__main__':main()
