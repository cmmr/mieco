import re,sys
for p in sys.argv[1:]:
    s=open(p).read()
    sep='\n' if p.endswith('NEWS.md') else ''
    s,n=re.subn(r'(?ms)^<<<<<<< [^\n]*\n(.*?)^=======\n(.*?)^>>>>>>> [^\n]*\n',lambda m:m.group(1)+sep+m.group(2),s)
    open(p,'w').write(s); print(p,n)
