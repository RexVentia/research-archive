from pathlib import Path
import subprocess
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt,Cm,RGBColor
from docx.enum.table import WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.style import WD_STYLE_TYPE
folder=Path(__file__).resolve().parent
root=folder.parent
parts=[f.read_text() for f in [folder/name for name in ('p1.md','p2.md','p3.md','p4.md')]]
source='\n\n'.join(parts)
docx=folder/'report.docx'
subprocess.run(['pandoc','--resource-path',str(folder),'-f','markdown','-t','docx','-o',str(docx)],input=source,text=True,check=True)
d=Document(docx)
sec=d.sections[0]
sec.page_width=Cm(21);sec.page_height=Cm(29.7);sec.top_margin=Cm(2.2);sec.bottom_margin=Cm(1.8);sec.left_margin=Cm(2.2);sec.right_margin=Cm(2.2);sec.header_distance=Cm(.85);sec.footer_distance=Cm(.75)
def setface(el,name):
    rpr=el.get_or_add_rPr()
    fonts=rpr.rFonts
    if fonts is None:fonts=OxmlElement('w:rFonts');rpr.insert(0,fonts)
    for a in ('ascii','hAnsi','eastAsia','cs'):fonts.set(qn('w:'+a),name)
for sty in d.styles:
    if sty.type in (WD_STYLE_TYPE.PARAGRAPH,WD_STYLE_TYPE.CHARACTER,WD_STYLE_TYPE.TABLE):
        setface(sty.element,'Noto Serif CJK SC')
for st in ('Normal','Body Text','First Paragraph','Compact'):
    if st not in d.styles:continue
    sty=d.styles[st];sty.font.size=Pt(10.5);sty.font.color.rgb=RGBColor.from_string('263942')
    pf=sty.paragraph_format;pf.space_after=Pt(5);pf.line_spacing=1.13;pf.widow_control=True
for rank,size in ((1,19),(2,13)):
    sy=next(sty for sty in d.styles if sty.name.lower()==f'heading {rank}');setface(sy.element,'Noto Sans CJK SC');sy.font.size=Pt(size);sy.font.bold=True;sy.font.color.rgb=RGBColor.from_string('145C59');sy.paragraph_format.space_before=Pt(8 if rank==2 else 2);sy.paragraph_format.space_after=Pt(5)
first=True
for p in d.paragraphs:
    if p.style.name.lower()=='heading 1':
        if not first:p.paragraph_format.page_break_before=True
        first=False
for table in d.tables:
 for i,row in enumerate(table.rows):
  for cell in row.cells:
    tcPr=cell._tc.get_or_add_tcPr()
    if i==0:
      elt=OxmlElement('w:shd');elt.set(qn('w:fill'),'E8F2EF');tcPr.append(elt)
    for p in cell.paragraphs:
      p.paragraph_format.line_spacing=1.04;p.paragraph_format.space_after=Pt(2);p.paragraph_format.space_before=Pt(2)
      for r in p.runs:
        r.font.size=Pt(9.5);r.bold=i==0
h=sec.header.paragraphs[0];h.alignment=WD_ALIGN_PARAGRAPH.LEFT
r=h.add_run('凝聚态理论   /   半无限铁磁自旋链');setface(r._r,'Noto Sans CJK SC');r.font.size=Pt(9);r.font.color.rgb=RGBColor.from_string('316B65')
p=sec.footer.paragraphs[0];p.alignment=WD_ALIGN_PARAGRAPH.RIGHT
r=p.add_run();fc=OxmlElement('w:fldSimple');fc.set(qn('w:instr'),'PAGE');r._r.addnext(fc)
# Preserve ordinary math delimiters as glyphs for the PDF importer.
for delimiter in list(d.element.xpath('.//m:d')):
    props=delimiter.find(qn('m:dPr'));expr=delimiter.findall(qn('m:e'))
    if props is None or len(expr)!=1:continue
    def symbol(tag, fallback):
        v=props.find(qn('m:'+tag));return v.get(qn('m:val')) if v is not None else fallback
    left=symbol('begChr','(');right=symbol('endChr',')')
    if (left,right) not in [('(',')'),('|','|'),('[',']'),('{','}')]:continue
    def literal(value):
        rr=OxmlElement('m:r');txt=OxmlElement('m:t');txt.text=value;rr.append(txt);return rr
    nodes=[literal(left),*list(expr[0]),literal(right)]
    parent=delimiter.getparent();pos=parent.index(delimiter)
    for off,el in enumerate(nodes):parent.insert(pos+off,el)
    parent.remove(delimiter)
d.save(docx)
