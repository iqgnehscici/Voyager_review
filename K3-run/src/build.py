"""Build local kernels under Windows using portable GCC. No changes to supplied archives."""
from pathlib import Path
import sys,re,os,subprocess,shutil,hashlib
src=Path('src'); hs=Path('data/hs-source')
env=Path('env')
tools=(env/'w64devkit/bin').resolve()
os.environ['PATH']=str(tools)+os.pathsep+os.environ['PATH']
def compile_(name,out,extra=(),cc='g++'):
    cmd=[cc,'-O3','-march=native','-static',str(name),'-o',str(out)]+list(extra)
    print(' '.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
    print(hashlib.sha256(out.read_bytes()).hexdigest(),out,flush=True)
def grow():
    s=(hs/'mdgrow.c').read_text()
    s=s.replace('#define MAXNEIGH 24','#define MAXNEIGH 128')
    s=s.replace('int main()\n{','int main(int argc, char** argv)\n{\n    if(argc!=3)return 9;\n    seed=strtoul(argv[1],NULL,10);targetpackfrac=strtod(argv[2],NULL);\n    if(!seed || targetpackfrac<0.4 || targetpackfrac>0.60) return 10;')
    s=s[:s.index('FILE *fp=fopen("/dev/urandom"')]+s[s.index('printf("Seed:'):]
    s=s.replace('    fprintf(file, "%d\\n%lf %lf %lf\\n"', '    fprintf(file, "%d\\n%.17g %.17g %.17g\\n"')
    s=s.replace('p1->neighbors[p1->nneigh++] = p2;', 'if (p1->nneigh>=MAXNEIGH || p2->nneigh>=MAXNEIGH) exit(8); p1->neighbors[p1->nneigh++] = p2;')
    s=s.replace('        stop = 1;\n    }\n\n    if (ev->type','        stop = 1; return;\n    }\n\n    if (ev->type')
    assert 'argc!=3' in s and '/dev/urandom' not in s and '%.17g' in s
    (src/'grow.c').write_text(s)
    compile_(src/'grow.c',env/'grow.exe', ['-std=gnu17','-I'+str(hs)], 'gcc')
def ka():
    s=Path('data/replay/code/ka_verlet.cpp').read_text()
    (src/'ka_verlet.cpp').write_text(s.replace('extern "C" int simulate','extern "C" __declspec(dllexport) int simulate'))
    for ct,n in [('on','ka-on'),('off','ka')]:
        compile_(src/'ka_verlet.cpp',env/(n+'.dll'),['-std=c++20','-shared','-ffp-contract='+ct])
def dll(x):
    compile_(src/(x+'.cpp'),env/(x+'.dll'),['-std=c++20','-shared','-ffp-contract=fast','-fno-math-errno'])
for key in sys.argv[1:]:
    if key=='grow':grow()
    elif key=='ka':ka()
    else:dll(key)
