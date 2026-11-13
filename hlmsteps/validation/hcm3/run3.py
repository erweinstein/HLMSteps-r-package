import os,re,subprocess,sys
sys.path.insert(0,'/home/claude/hlmlab'); from hlm import text, DATA
BASE=['nonlin:n','numit:5000','stopval:0.0000000001','accel:5','level1weight:none','rowweight:none','clusterweight:none','hypoth:n','resfiltype:spss',
      'resfil1:n','resrow:n','rescol:n','resclus:n','title:c3','fulloutput:n']
def run(exe, name, model, mdm, extra=(), answers='n\n'*20, timeout=3000):
    L=['#c3']+model+BASE+list(extra)+[f'output:C:\\data\\{name}.html']
    open(f'{DATA}/{name}.hlm','w').write('\r\n'.join(L)+'\r\n')
    try: os.remove(f'{DATA}/{name}.html')
    except FileNotFoundError: pass
    env=dict(os.environ,DISPLAY=':99',WINEPREFIX='/root/wineprefix',WINEDEBUG='-all')
    p=subprocess.run(['wine',rf'C:\Program Files (x86)\HLM Software\HLM for Windows\{exe}.exe',mdm,f'{name}.hlm'],cwd=DATA,env=env,capture_output=True,text=True,timeout=timeout,input=answers)
    try: out=open(f'{DATA}/{name}.html',encoding='latin-1').read()
    except FileNotFoundError: return None,p.stdout[-3000:]+p.stderr[-500:]
    open(f'/home/claude/h3c/{name}.txt','w').write(text(out))
    return text(out),p.stdout
if __name__=='__main__':
    import json
    M=json.load(open(sys.argv[1]))
    for nm,(model,extra) in M.items():
        t,so=run('hcm3',nm,model,'c3.mdm',extra)
        print(nm,'FAIL' if t is None else 'ok', '' if t else so[-1500:])
