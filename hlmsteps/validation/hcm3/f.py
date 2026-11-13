from run3 import run
import re, sys, json
ex=["fixtau:3","fixdelta1:3","fixdelta2:3","deflection:independent"]
H="level1:Y=INTRCPT1+YEAR+RANDOM"
V={'f1':[H,"rowcol:INTRCPT1=theta+EXPER(random)+randomb+randomc","clus:theta=ICPTCLUS+randomd","clus:EXPER=ICPTCLUS","rowcol:YEAR=theta","clus:theta=ICPTCLUS+randomd"],
   'f2':[H,"rowcol:INTRCPT1=theta+FEMALE(random)+randomb+randomc","clus:theta=ICPTCLUS+randomd","clus:FEMALE=ICPTCLUS","rowcol:YEAR=theta+randomb","clus:theta=ICPTCLUS"],
   'f3':[H,"rowcol:INTRCPT1=theta+FEMALE(fixed)+randomb+randomc","clus:theta=ICPTCLUS+randomd","clus:FEMALE=ICPTCLUS+SECTOR(fixed)+randomd","rowcol:YEAR=theta","clus:theta=ICPTCLUS"],
   'f4':[H,"rowcol:INTRCPT1=theta+randomb+randomc","clus:theta=ICPTCLUS+randomd","rowcol:YEAR=theta+randomb","clus:theta=ICPTCLUS+SECTOR(random)+randomd"],
   'f5':[H,"rowcol:INTRCPT1=theta+EXPER(random)+randomb+randomc","clus:theta=ICPTCLUS+randomd","clus:EXPER=ICPTCLUS+SECTOR(fixed)","rowcol:YEAR=theta","clus:theta=ICPTCLUS"],
   'f6':[H,"rowcol:INTRCPT1=theta+FEMALE(fixed)+EXPER(fixed)+randomb+randomc","clus:theta=ICPTCLUS+SECTOR(fixed)+randomd","clus:FEMALE=ICPTCLUS","clus:EXPER=ICPTCLUS+SECTOR(fixed)","rowcol:YEAR=theta+randomb+randomc","clus:theta=ICPTCLUS+SECTOR(fixed)"]}
for k in (sys.argv[1:] or V):
    t,so=run('hcm3','c3'+k,V[k],'c3.mdm',ex,timeout=2500)
    print(k, re.findall(r'Deviance\s*=\s*([\d.]+)',t or ''), flush=True)
