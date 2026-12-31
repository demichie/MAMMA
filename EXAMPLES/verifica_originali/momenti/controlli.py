"""Verifica dell'esempio AbAnDi con due popolazioni e almeno due momenti."""
from pathlib import Path
import re
import sys

base = Path(__file__).resolve().parent
sys.path.insert(0, str(base.parent))
from verifica import analyze


def check(name):
    d = base / name / 'MoM'
    result = analyze(d)
    assert result and result[2] == 'OK', result
    inp = (d / 'conduit_solver.inp').read_text()

    def pair(key):
        line = re.search(r'\b' + key + r'\s*=(.*)', inp)[1]
        return [float(v) for v in line.split(',')[:2]]

    params = list(zip(*(pair(k) for k in
                        ('RHO0_C','C0_C','P0_C','GAMMA_C','CV_C','BETA0','BETA_MAX'))))
    n = int(re.search(r'\bN_MOM\s*=\s*(\d+)', inp)[1])
    second = 8 + 2*n
    comp = second + 2*n + 1
    width = comp + 15
    v = list(map(float, next(d.glob('*_p.std')).read_text().split()))
    errors = [0.] * 4
    beta_err = deficit = 0.
    for offset in range(0, len(v), width):
        x = v[offset:offset+width]
        assert min(x[8:comp-1] + x[comp:comp+3]) >= 0 and 0 <= sum(x[-3:-1]) <= 1
        # Flussi di Ab+An e Di, inclusa la parte solida, e numero di fenocristalli.
        flux = [val*x[3]*x[-1]**2 for val in
                (x[10]+x[11]+x[comp]+x[comp+1],
                 x[second+2]+x[second+3]+x[comp+2], x[9], x[second+1])]
        if not offset:
            initial = flux
        errors = [max(err, abs(f/f0-1)) for err,f,f0 in zip(errors,flux,initial)]
        for i,(rho,c,p,g,cv,lo,hi) in enumerate(params):
            j = 8 + 2*n*i
            density = (x[1] + rho*c*c/g - p)/(x[5]*cv*(g-1))
            beta = (x[j+2]+x[j+3])/((1-x[7])*density)
            if not offset:
                assert abs(beta-lo) < 1e-10
            beta_err = max(beta_err, abs(x[-3+i]-max(lo,min(hi,beta))))
            for k in range(j,j+2*(n-2)):
                # m0*m2 >= m1^2 e m1*m3 >= m2^2 per entrambe le popolazioni.
                a,b = x[k]*x[k+4], x[k+2]**2
                if b:
                    deficit = max(deficit, 1-a/b)
    print(name, 'u_in', result[6], 'beta', sum(x[-3:-1]), 'errore beta', beta_err,
          'errori flussi', errors, 'deficit momenti', deficit)
    assert max(errors + [beta_err, deficit]) < 1e-8
    return result


if __name__ == '__main__':
    for job in sys.argv[1:] or ['standard','fine_2m5','stima_2p1','due_momenti']:
        check(job)
