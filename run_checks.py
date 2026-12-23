"""Quick reproduction checks. usage: python run_checks.py"""
import glob,hashlib,os,re,subprocess,sys
R=os.path.dirname(os.path.abspath(__file__)); V=os.path.join(R,'verification'); bad=0; env=dict(os.environ,PYTHONIOENCODING='utf-8',OMP_NUM_THREADS='1')
n=0
for h in glob.glob(os.path.join(V,'OP*RULE*.sha256')):
    for d,f in re.findall(r'^([0-9a-f]{64}) [ *](.+?)\s*$',open(h,encoding='utf-8').read(),re.M):
        p=os.path.join(V,os.path.basename(f.replace('\\','/')))
        if not f.endswith('.md'): continue
        ok=os.path.exists(p) and hashlib.sha256(open(p,'rb').read()).hexdigest()==d; n+=1; bad+=not ok
        if not ok: print('HASH MISMATCH OR MISSING',os.path.basename(h),f)
print(n,'criteria files checked')
def run(name,args,cwd,need=()):
    global bad
    r=subprocess.run([sys.executable]+args,cwd=cwd,env=env,capture_output=True,text=True,encoding='utf-8'); miss=[x for x in need if x not in r.stdout]; ok=r.returncode==0 and not miss; bad+=not ok
    print('PASS' if ok else 'FAIL',name,'' if ok else (miss or r.stderr[-600:]))
run('event-count tables',['op37_tables.py'],V,['[16, 54, 106, 230, 621, 2937]','[19, 67, 132, 288, 781, 3703]','[10, 31, 58, 122, 320, 1474]','finite 0.0621, below 2T 0.0561'])
run('limit against Monte Carlo',['op34_limit.py'],V,['PASS'])
run('bound code acceptance tests',['op30_acceptance.py'],V,['23 of 23 passed'])
run('threshold bounds, support split',['op32_support.py'],V)
run('figures',['make_figures.py'],os.path.join(R,'figures'))
print('ALL PASSED' if not bad else f'{bad} PROBLEM(S)'); sys.exit(bool(bad))
