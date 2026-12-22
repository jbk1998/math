"""A vector plot of the independent sample, expressed in millionths of a cost unit."""
import csv
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import numpy as np
for name,tag in [('ds',''),('dsb','-Bold')]:
 pdfmetrics.registerFont(TTFont(name,'/usr/share/fonts/truetype/dejavu/DejaVuSans'+tag+'.ttf'))
A=list(csv.reader(open('final.csv')))
v=[int(r[4])/(10000*(1<<37))*1e6 for r in A if int(r[1])==500]
c=canvas.Canvas('distribution.pdf',pagesize=(502,137))
c.setTitle('Minimum additional cost to change at least 500 out of 10,000 rows')
def col(z):c.setFillColor(HexColor(z));c.setStrokeColor(HexColor(z))
def X(x):return 24+2.4*x
def Y(y):return 21+.77*y
def label(x,y,s,font='ds',size=8,clr='#1d3845'):
 col(clr);c.setFont(font,size);c.drawString(x,y,s)
counts,edges=np.histogram(v,bins=np.arange(0,196,5))
assert counts.sum()==768
for k in (0,25,50,75):
 col('#c9d6db'); c.setLineWidth(.45);c.line(24,Y(k),492,Y(k));label(5,Y(k)-2,str(k))
for j,h in enumerate(counts):
 col('#34788a');c.rect(X(edges[j])+.7,21,10.6,Y(h)-21,fill=1,stroke=0)
for z in (0,25,50,75,100,125,150,175):
 label(X(z)-4,7,str(z))
for x,y,s,clr in [(66.6,118,'Cubic forecast   66.6','#ab4a26'),(79.177,102,'Sample mean   79.2','#102e39'),(140,86,'95% budget   140','#046a48')]:
 col(clr);c.setLineWidth(1.2);c.line(X(x),21,X(x),y+2);label(X(x)+4,y,s,'dsb',8.9,clr)
label(4,120,'Matrices per bin','dsb',8.1)
print('largest bin',counts.max(),'below 140',sum(x<=140 for x in v))
c.save()
