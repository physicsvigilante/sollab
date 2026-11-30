from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'template.html').read_text()
for name in ['geometry','model','viewer']:
    s=s.replace('/* '+name.upper()+' */',(p/(name+'.js')).read_text())
(p/'workbench.html').write_text(s)
