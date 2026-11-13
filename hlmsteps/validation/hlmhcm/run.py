import os,re,subprocess,sys
sys.path.insert(0,'/home/claude/hlmlab'); from hlm import text, DATA
BASE=['nonlin:n','numit:100000','stopval:0.0000000001','fixtau:3','fixdelta:3','fixomega:3','accel:5','hypoth:n','resfiltype:spss',
      'resfil1:n','resfil2:n','resrow:n','rescol:n','title:hh','fulloutput:n']
def run(name, model, mdm='hh.mdm', timeout=3000):
    L=['#hh']+model+BASE+[f'output:C:\\data\\{name}.html']
    open(f'{DATA}/{name}.hlm','w').write('\r\n'.join(L)+'\r\n')
    try: os.remove(f'{DATA}/{name}.html')
    except FileNotFoundError: pass
    env=dict(os.environ,DISPLAY=':99',WINEPREFIX='/root/wineprefix',WINEDEBUG='-all')
    p=subprocess.run(['wine',r'C:\Program Files (x86)\HLM Software\HLM for Windows\hlmhcm.exe',mdm,f'{name}.hlm'],cwd=DATA,env=env,capture_output=True,text=True,timeout=timeout,input='n\n'*20)
    try: out=open(f'{DATA}/{name}.html',encoding='latin-1').read()
    except FileNotFoundError: out=''
    t=text(out); open(f'/home/claude/hh/{name}.txt','w').write(t)
    return t
L1="level1:MATH=INTRCPT1+AGE8+RANDOM"
M={'h1':[L1,"level2:INTRCPT1=INTRCPT2+random","rowcol:INTRCPT2=theta+randomb+randomc","level2:AGE8=INTRCPT2+random","rowcol:INTRCPT2=theta+randomb+randomc"],
   'h2':[L1,"level2:INTRCPT1=INTRCPT2+BLACK+random","rowcol:INTRCPT2=theta+DISADV(fixed)+randomb+randomc","rowcol:BLACK=theta",
         "level2:AGE8=INTRCPT2+BLACK+random","rowcol:INTRCPT2=theta+DISADV(fixed)+randomb+randomc","rowcol:BLACK=theta"],
   'h3':[L1,"level2:INTRCPT1=INTRCPT2+BLACK+random","rowcol:INTRCPT2=theta+SCHPOV(fixed)+DISADV(random)+randomb+randomc","rowcol:BLACK=theta",
         "level2:AGE8=INTRCPT2+BLACK+random","rowcol:INTRCPT2=theta+DISADV(fixed)+randomb","rowcol:BLACK=theta"],
   'h4':[L1,"level2:INTRCPT1=INTRCPT2+FEMALE+BLACK+random","rowcol:INTRCPT2=theta+SCHPOV(random)+randomb+randomc","rowcol:FEMALE=theta","rowcol:BLACK=theta+SCHPOV(fixed)+DISADV(fixed)",
         "level2:AGE8=INTRCPT2+random","rowcol:INTRCPT2=theta"],
   'h5':[L1,"level2:INTRCPT1=INTRCPT2+BLACK+random","rowcol:INTRCPT2=theta+randomb","rowcol:BLACK=theta",
         "level2:AGE8=INTRCPT2+BLACK","rowcol:INTRCPT2=theta+randomc","rowcol:BLACK=theta+DISADV(fixed)"],
   'h6':[L1,"level2:INTRCPT1=INTRCPT2+random","rowcol:INTRCPT2=theta+SCHPOV(fixed)+randomc","level2:AGE8=INTRCPT2+random","rowcol:INTRCPT2=theta+randomb+randomc"]}
if __name__=='__main__':
    for k in (sys.argv[1:] or M):
        t=run(k,M[k]); print(k, re.findall(r'Deviance\s*=\s*([\d.]+)',t), re.findall(r'Final Results - iteration (\d+)',t), flush=True)
