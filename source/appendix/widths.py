"""Compare the critical products to the thin rectangular range, using squared lengths."""
from fractions import Fraction as Q
from pathlib import Path
import json,runpy,math
if not __debug__: raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
for name,x in [('retuned','.031726')]:
    base=root/name
    data=json.loads((base/'witness.json').read_text())
    model=runpy.run_path(str(base/'model.py'))
    X,Y,E,R=[model[k] for k in ['X','Z','L','H']]
    E/=2
    R/=2
    a,b,c=X-E-R,Y-R,X-E
    (row,)=[r for r in data['responses'] if Q(r['lo'])==Q(x) and r.get('mode','late')=='late' and r['side']=='A']
    sqratios=[]
    ss=[list(map(Q,r)) for r in row['scales']]
    for (_,x1,y1,u,w),(_,x2,y2,_,_) in zip(ss,ss[1:]+[[0]*5]):
        v2=(b*(x1-x2))**2+(c*(y1-y2))**2+(b*b+c*c-a*a)*(x1-x2)*(y1-y2)
        dims=(v2,u*u,w*w)
        sqratios.append(min(dims)/max(dims))
    assert min(sqratios)>Q('.589')**2 and max(sqratios)<Q('.603')**2
    print(name,len(ss),'products, min and max ratios',math.sqrt(min(sqratios)),math.sqrt(max(sqratios)))
    # The format disk value for widths (X,Y,X) in its acute regime
    if name=='retuned':
        assert Y**2<2*X**2
        # Circumdiameter of the triangle of side lengths X,Y,X.
        price_squared=4*X**4/(4*X**2-Y**2)
        suffix=model['u']-model['ell']
        assert (Q("1.81608")-suffix)**2 < price_squared < (Q("1.81609")-suffix)**2
        print('Format only, circumdiameter with suffix',math.sqrt(price_squared)+float(suffix))
