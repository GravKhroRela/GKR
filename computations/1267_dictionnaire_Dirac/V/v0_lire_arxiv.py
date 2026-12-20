# Lit les métadonnées arXiv téléchargées (données non fiables) : titre, auteurs, journal_ref, doi.
import sys, xml.etree.ElementTree as ET
ns={'a':'http://www.w3.org/2005/Atom','x':'http://arxiv.org/schemas/atom'}
for f in sys.argv[1:]:
    try:
        r=ET.parse(f).getroot()
    except Exception as e:
        print(f,'ERREUR',e); continue
    for e in r.findall('a:entry',ns):
        t=(e.findtext('a:title',default='',namespaces=ns) or '').split()
        au=[a.findtext('a:name',namespaces=ns) for a in e.findall('a:author',ns)]
        jr=e.findtext('x:journal_ref',default='-',namespaces=ns)
        doi=e.findtext('x:doi',default='-',namespaces=ns)
        print(f.split('/')[-1],'|',' '.join(t),'|',', '.join(au),'|',jr,'|',doi)
