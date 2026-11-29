"""Hand-built SVG explaining f, c, r, w_cell and scenario names."""
import sys
OUT = sys.argv[1]
INK="#1F2328"; INK2="#555B66"; GRID="#D0D7DE"; DROP="#F3F5F8"; DROPL="#8A8F98"
CELL="#3B6FB6"; SOUP="#D1495B"; RBC="#8E1B2B"; OWN="#F2A7B0"
W=960
o=[]
def t(x,y,s,size=14,w="normal",c=INK,a="start"):
    s=s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")
    o.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{w}" fill="{c}" text-anchor="{a}">{s}</text>')
def r(x,y,w,h,f,rx=0,stroke=None):
    st=f' stroke="{stroke}" stroke-width="1.5"' if stroke else ""
    o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{f}"{st}/>')
def circ(x,y,rad,f,stroke=None):
    st=f' stroke="{stroke}" stroke-width="2"' if stroke else ""
    o.append(f'<circle cx="{x}" cy="{y}" r="{rad}" fill="{f}"{st}/>')
def line(x1,y1,x2,y2,c=GRID,w=1.5,dash=None):
    d=f' stroke-dasharray="{dash}"' if dash else ""
    o.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"{d}/>')
def head(y,letter,title,sub):
    t(30,y,f"{letter}: {title}",19,"bold")
    t(30,y+24,sub,14,c=INK2)
def sep(y): line(30,y,930,y)

y=40
# ---- f ----
head(y,"f","How much extra soup group B gets",
     "The share of a typical group B cell's counts that comes from added soup. Group A gets none.")
bx=180; bw=560; by=y+50
for i,(lab,f) in enumerate([("f = 0",0),("f = 0.02",0.02),("f = 0.05",0.05),("f = 0.10",0.10),("f = 0.20",0.20)]):
    yy=by+i*30
    t(bx-14,yy+15,lab,14,a="end")
    r(bx,yy,bw*(1-f),20,CELL)
    if f>0: r(bx+bw*(1-f),yy,bw*f,20,SOUP)
    t(bx+bw+12,yy+15,["no extra soup (baseline)","2% added soup","5%","10%","20%"][i],13,c=INK2)
t(bx,by+5*30+14,"cell's own RNA",13,c=INK2); circ(bx-10,by+5*30+9,6,CELL)
t(bx+150,by+5*30+14,"added soup",13,c=INK2); circ(bx+140,by+5*30+9,6,SOUP)
t(bx+270,by+5*30+14,"2-5% is close to one real dataset (Tal1); 10-20% is severe.",13,c=INK2)
y=by+5*30+40; sep(y)

# ---- c ----
y+=40
head(y,"c","How much soup reaches a cell compared with an empty droplet",
     "Nobody can measure this in real data, so two values were tested.")
cy=y+105
def drop(x,n,cell=True):
    circ(x,cy,40,DROP,DROPL)
    if cell: circ(x,cy,17,CELL)
    import math
    for k in range(n):
        a=2*math.pi*k/max(n,1)-math.pi/2
        circ(x+29*math.cos(a),cy+29*math.sin(a),4.5,SOUP)
drop(140,1,False); t(140,cy+62,"Empty droplet",14,"bold",a="middle"); t(140,cy+80,"1 unit of soup",13,c=INK2,a="middle")
drop(400,1); t(400,cy+62,"Cell, c = 1",14,"bold",a="middle"); t(400,cy+80,"same soup as an empty droplet",13,c=INK2,a="middle"); t(400,cy+98,"(lower bound)",13,c=INK2,a="middle")
drop(690,6); t(690,cy+62,"Cell, c = 6",14,"bold",a="middle"); t(690,cy+80,"6 times the soup of an empty droplet",13,c=INK2,a="middle"); t(690,cy+98,"(SoupX's estimate on another dataset)",13,c=INK2,a="middle")
y=cy+125; sep(y)

# ---- r ----
y+=40
head(y,"r","How soup-like a gene is, which decides its class",
     "r = gene's share in the added soup ÷ gene's share in the cell type. r = 10: ten times more common in the soup.")
lx=90; lw=780; ly=y+95
pos={0:0,1:0.22,3:0.42,10:0.66,"max":1.0}
def X(k): return lx+lw*pos[k]
segs=[(0,1,"#DCE8F7","Class A","Planted difference,","not soup-rich"),
      (1,3,"#EEEEEE","Not planted","","(ordinary genes)"),
      (3,10,"#E3DAF5","Class C","Planted difference,","moderately soup-rich"),
      (10,"max","#F7D9DD","Class B","No planted difference,","strongly soup-rich")]
for a,b,col,name,l1,l2 in segs:
    r(X(a),ly-34,X(b)-X(a),34,col)
    mx=(X(a)+X(b))/2
    t(mx,ly-12,name,14,"bold",a="middle")
    t(mx,ly+56,l1,13,c=INK2,a="middle"); t(mx,ly+73,l2,13,c=INK2,a="middle")
line(lx,ly,lx+lw,ly,INK2,2)
for k,lab in [(0,"0"),(1,"1"),(3,"3"),(10,"10")]:
    line(X(k),ly,X(k),ly+8,INK2,2); t(X(k),ly+26,lab,13,a="middle")
t(lx+lw,ly+26,"r →",13,a="end")
t(lx+lw-8,ly-46,"e.g. hemoglobin in non-blood cells",12,c=INK2,a="end")
y=ly+100; sep(y)

# ---- w_cell ----
y+=40
head(y,"w_cell","Stress test: what if the soup in cells differs from the soup in empty droplets?",
     "Share of red-blood-cell RNA in the soup given to cells. The soup in empty droplets always had 50%.")
by=y+50; bx=260; bw=420
rows=[("Empty droplets",0.5,"always 50%"),("w_cell = 0",0.0,"cells got none: strong mismatch"),("w_cell = 0.25",0.25,"moderate mismatch"),
      ("w_cell = 0.50",0.5,"match (the main benchmark)"),("w_cell = 0.75",0.75,"moderate mismatch"),("w_cell = 1",1.0,"cells got only red-cell soup: strong")]
for i,(lab,w,note) in enumerate(rows):
    yy=by+i*30+(12 if i>0 else 0)
    t(bx-14,yy+15,lab,14,"bold" if i==0 else "normal",a="end")
    if w>0: r(bx,yy,bw*w,20,RBC)
    if w<1: r(bx+bw*w,yy,bw*(1-w),20,OWN)
    t(bx+bw+12,yy+15,note,13,c=INK2)
yy=by+6*30+28
circ(bx-4,yy-5,6,RBC); t(bx+8,yy,"red-blood-cell RNA",13,c=INK2)
circ(bx+170,yy-5,6,OWN); t(bx+182,yy,"the sample's own soup",13,c=INK2)
y=yy+28; sep(y)

# ---- names ----
y+=40
head(y,"Scenario names","how they combine f, c and w_cell",
     "Used in file names, logs and some report tables.")
ex=[("f0","no extra soup (the baseline for each seed)"),
    ("c6_f0.10","c = 6, f = 0.10: cells get 6× the empty-droplet soup; 10% extra soup in group B"),
    ("c1_f0.02","c = 1, f = 0.02"),
    ("mm_w0.25_c6_f0.10","mismatch test: w_cell = 0.25, c = 6, f = 0.10")]
for i,(n,d) in enumerate(ex):
    yy=y+58+i*30
    r(60,yy-18,190,26,"#F3F5F8",4)
    o.append(f'<text x="70" y="{yy}" font-size="14" font-family="Menlo, Consolas, monospace" fill="{INK}">{n}</text>')
    t(268,yy,d,14)
H=y+58+4*30+20
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Helvetica, Arial, sans-serif">',
     '<title>What f, c, r and w_cell mean, and how scenario names combine them</title>',
     f'<rect x="0" y="0" width="{W}" height="{H}" rx="14" fill="#FFFFFF"/>']+o+['</svg>']
open(f"{OUT}/parameters_explained.svg","w").write("\n".join(svg))
print(H)
