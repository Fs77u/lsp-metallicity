import sys, re, html
from reportlab.lib.pagesizes import A4
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Preformatted
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
pdfmetrics.registerFont(TTFont('WQY','/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc',subfontIndex=0))
F='WQY'
from reportlab.lib.fonts import addMapping
for b_ in (0,1):
    for i_ in (0,1): addMapping('WQY',b_,i_,'WQY')
src, out, title = sys.argv[1:4]
body=ParagraphStyle('b',fontName=F,fontSize=9,leading=13,wordWrap='CJK')
h1=ParagraphStyle('h1',parent=body,fontSize=13,leading=18,spaceBefore=8,spaceAfter=4)
h2=ParagraphStyle('h2',parent=body,fontSize=11,leading=15,spaceBefore=6,spaceAfter=3)
li=ParagraphStyle('li',parent=body,leftIndent=12,bulletIndent=2)
def fmt(s):
    s=s.replace('\u2212','-').replace('\u2012','-')
    s=html.escape(s)
    s=re.sub(r'\*\*(.+?)\*\*',r'<b>\1</b>',s)
    s=re.sub(r'`([^`]+)`',r'<font face="WQY">\1</font>',s)
    return s
story=[Paragraph(fmt(title),h1)]
para=[]; item=None
def flush():
    global para, item
    if item: story.append(Paragraph(fmt(' '.join(item[1])),li,bulletText=item[0])); item=None
    if para: story.append(Paragraph(fmt(' '.join(para)),body)); story.append(Spacer(1,4)); para=[]
for line in open(src,encoding='utf-8').read().split('\n'):
    s=line.rstrip()
    if not s.strip(): flush(); continue
    if s.startswith('# '): flush(); story.append(Paragraph(fmt(s[2:]),h1)); continue
    if s.startswith('## ') or s.startswith('### '): flush(); story.append(Paragraph(fmt(s.lstrip('#').strip()),h2)); continue
    if s.strip()=='---': flush(); story.append(Spacer(1,8)); continue
    m=re.match(r'^\s*([-*]|\d+\.)\s+(.*)',s)
    if m: flush(); item=('•' if m.group(1) in '-*' else m.group(1),[m.group(2)]); continue
    if item and s.startswith(' '): item[1].append(s.strip()); continue
    if s.startswith('|'): flush(); story.append(Paragraph(fmt(s),body)); continue
    if item: item[1].append(s.strip()); continue
    para.append(s.strip())
flush()
SimpleDocTemplate(out,pagesize=A4,leftMargin=50,rightMargin=50,topMargin=50,bottomMargin=50,title=title).build(story, onFirstPage=lambda c,d: c.setFont(F,9), onLaterPages=lambda c,d: c.setFont(F,9))
