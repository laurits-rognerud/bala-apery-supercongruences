"""Cross-check the mixed-number counter against an exhaustive subset enumeration."""
import itertools
import pathlib
import subprocess
import sys

def largest_independent(k,n):
    progressions=[sum(1 << (x+i*d) for i in range(k))
                  for d in range(1, (n-1)//(k-1)+1)
                  for x in range(n-(k-1)*d)]
    return max(mask.bit_count() for mask in range(1<<n)
               if all(mask & ap != ap for ap in progressions))

if __name__=="__main__":
    solver=str(pathlib.Path(sys.argv[1]).resolve())
    for n in range(2,16):
        for k in range(2,n+1):
            need=n-largest_independent(k,n)
            for t in (need-1,need):
                result=subprocess.run([solver,str(k),str(n),str(t)],capture_output=True)
                # This checker interprets 0 as the exhaustive impossibility result.
                if result.returncode != int(t>=need):
                    raise ValueError((k,n,t,result.stdout,result.stderr))
    print("All boundary cases through N=15 matched exhaustive subset enumeration.")
