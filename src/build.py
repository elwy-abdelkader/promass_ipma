import re
order=['promass_data.js','core.js','rawreader.js','msxml.js','chem.js','seqengine.js','analysis.js']
core='\n'.join(re.sub(r"if \(typeof module !== 'undefined'\)[^\n]*\n?","",open(f).read()) for f in order)
t=open('template.html').read()
open('../index.html','w').write(t.replace('/*CORE*/',core))
