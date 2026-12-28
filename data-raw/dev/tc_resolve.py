# Resolves conflicts in src/core/tests/test_core.c where two branches each added a test function before main()
# (the first conflict: ours, closed, then theirs, which keeps the shared closing brace) and a call in main() (union).
import re,sys
p='src/core/tests/test_core.c'; s=open(p).read()
pat=r'(?ms)^<<<<<<< [^\n]*\n(.*?)^=======\n(.*?)^>>>>>>> [^\n]*\n'
ms=list(re.finditer(pat,s)); print(len(ms),'conflicts')
out=[];last=0
for k,m in enumerate(ms):
    out.append(s[last:m.start()])
    big=len(m.group(1))>300 and len(m.group(2))>300
    out.append(m.group(1)+("}\n\n\n//======================================================\n" if big else "")+m.group(2))
    last=m.end()
out.append(s[last:]); open(p,'w').write(''.join(out))
