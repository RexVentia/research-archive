"""Generate the editable XeLaTeX manuscript and a linear-text layer for its mathematics.

Run this script next to manuscript.md, then run xelatex twice on manuscript.tex.
Pandoc supplies the Markdown syntax tree and MathML, so visual and copyable math
come from the same TeX expression. No network service is used.
"""
import json
from pathlib import Path
import re
import subprocess
import unicodedata
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parent

def pandoc(args, data):
    return subprocess.run(["pandoc", *args], input=data, text=True,
                          capture_output=True, check=True).stdout

def extract_math(tree):
    if isinstance(tree, dict):
        if tree.get("t")=="Math":
            yield tree["c"][1]
        else:
            for value in tree.values():
                yield from extract_math(value)
    elif isinstance(tree,list):
        for item in tree:
            yield from extract_math(item)

def plain_math(element):
    tag=element.tag.split("}")[-1]
    children=list(element)
    if tag=="semantics":
        return plain_math(children[0])
    if tag=="annotation":
        return ""
    if tag in {"mi","mo","mn","mtext"}:
        original="".join(element.itertext())
        if original in {"ℛ","𝒜"}:
            return original
        word=unicodedata.normalize("NFKC",original)
        if element.get("mathvariant")=="script":
            return {"R":"ℛ","A":"𝒜"}.get(word,word)
        if tag=="mo" and word=="ln":
            return "ln "
        return word.replace("∗","*").replace("∣","|").replace("\u2062","").replace("\u2061","")
    if tag=="mspace":
        return " "
    vals=[plain_math(c) for c in children]
    def group(word):
        if len(word)==1 or re.fullmatch(r"\d+(?:\.\d+)?|[A-Za-z]+|[^\W\d_]+_[A-Za-z0-9+\-−*]+",word):
            return word
        return "("+word+")"
    def index(word):
        return word if len(word)==1 or word.isalnum() else "("+word+")"
    if tag=="mfrac":
        return group(vals[0])+"/"+group(vals[1])
    if tag in {"msub","munder"}:
        return vals[0]+"_"+index(vals[1])
    if tag in {"msup","mover"}:
        if vals[1] in {"^","ˆ","̂"}:
            return "hat("+vals[0]+")"
        if vals[1] in {"˜","~","̃"}:
            return "tilde("+vals[0]+")"
        if vals[1].strip() in {"‾","¯","̄","̅"}:
            return "mean("+vals[0]+")"
        if vals[1] in {"′","′′","″"}:
            return vals[0]+vals[1]
        return vals[0]+"^"+index(vals[1])
    if tag in {"msubsup","munderover"}:
        return vals[0]+"_"+index(vals[1])+"^"+index(vals[2])
    if tag=="msqrt":
        return "√("+"".join(vals)+")"
    if tag=="mfenced":
        return element.get("open","(")+",".join(vals)+element.get("close",")")
    if tag=="mtable":
        return " | ".join(vals)
    if tag=="mtr":
        return " ".join(vals)
    return "".join(vals)

def split_number(formula):
    found=re.fullmatch(r"(.+?)\.\s*\\qquad\s*\((?:\\mathrm\{([AB])\})?(\d+)\)\s*",formula,re.S)
    if not found:
        return formula.rstrip("."),None
    return found[1],(found[2] or "")+found[3]

def math_texts(tree):
    exprs=list(dict.fromkeys(split_number(s)[0] for s in extract_math(tree)))
    doc=dict(tree,blocks=[{"t":"Para","c":[{"t":"Math","c":[{"t":"InlineMath"},s]}]} for s in exprs])
    html=pandoc(["-f","json","-t","html5","--mathml","--wrap=none"],json.dumps(doc))
    items=ET.fromstring("<list>"+html+"</list>").findall(".//{http://www.w3.org/1998/Math/MathML}math")
    if len(items)!=len(exprs):
        raise ValueError("Incomplete MathML conversion")
    return {s:plain_math(m).strip() for s,m in zip(exprs,items)}

ESC={"\\":r"\textbackslash{}", "#":r"\#", "$":r"\$", "%":r"\%",
     "&":r"\&", "_":r"\_", "{":r"\{", "}":r"\}", "~":r"\textasciitilde{}",
     "^":r"\textasciicircum{}", "\u3000":r"\hspace{.85em}",
     "₂":r"\textsubscript{2}", "₃":r"\textsubscript{3}"}
def escaped(s):
    return "".join(ESC.get(c,c) for c in s)
def as_hex(s):
    return "FEFF"+s.encode("utf-16-be").hex().upper()
def rawtext(inlines):
    return "".join((i.get("c","") if i["t"]=="Str" else " ") for i in inlines)

PREAMBLE=r"""
% !TeX program = xelatex
% Compile twice from this directory. The six figure PDFs are in results/.
\documentclass[a4paper,11pt]{article}
\usepackage{fontspec,amsmath,unicode-math,graphicx,booktabs,array,geometry}
\usepackage{needspace,fancyhdr,hyperref}
\geometry{left=22mm,right=22mm,top=22mm,bottom=22mm,headheight=14pt,headsep=7mm,footskip=11mm}
\setmainfont[ItalicFont={Noto Serif CJK SC},ItalicFeatures={FakeSlant=.17}]{Noto Serif CJK SC}
\setsansfont{Noto Sans CJK SC}
\newfontfamily\western{Latin Modern Roman}
\setmathfont{Latin Modern Math}
\XeTeXlinebreaklocale "zh"
\XeTeXlinebreakskip=0pt plus .06em
\hypersetup{unicode=true,hidelinks,pdfauthor={},pdftitle={双段热整流器的性能界与长度容差设计},pdfsubject={一维稳态傅里叶导热}}
\setlength{\parindent}{0pt}
\setlength{\parskip}{4.4pt plus .5pt minus .4pt}
\setlength{\abovedisplayskip}{5.5pt plus 2pt minus 1pt}
\setlength{\belowdisplayskip}{5.5pt plus 2pt minus 1pt}
\setlength{\abovedisplayshortskip}{3pt}
\setlength{\belowdisplayshortskip}{4pt}
\setlength{\emergencystretch}{2em}
\setlength{\rightskip}{0pt plus 1fil}
\clubpenalty=10000
\widowpenalty=10000
\raggedbottom
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\sffamily\fontsize{8}{10}\selectfont 一维稳态导热}
\fancyhead[R]{\sffamily\fontsize{8}{10}\selectfont 双段热整流器\quad 修订于 2026-11-26}
\fancyfoot[C]{\western\small\thepage}
\renewcommand{\headrulewidth}{0pt}
\newcommand{\inlineformula}[2]{\leavevmode\allowbreak\mbox{\(\special{pdf:code /Span << /ActualText <#1> >> BDC}#2\special{pdf:code EMC}\)}}
\newcommand{\displayformula}[2]{\special{pdf:code /Span << /ActualText <#1> >> BDC}#2\special{pdf:code EMC}}
\newcommand{\paperheading}[2]{\Needspace{4.8\baselineskip}\par\addvspace{12pt}\phantomsection\addcontentsline{toc}{section}{#1}{\sffamily\bfseries\fontsize{15}{20}\selectfont #2\par}\nobreak\smallskip}
\newcommand{\subheading}[2]{\Needspace{3.7\baselineskip}\par\addvspace{7pt}\phantomsection\addcontentsline{toc}{subsection}{#1}{\sffamily\bfseries\fontsize{11.7}{16}\selectfont #2\par}\nobreak}
\newcommand{\legendtext}[1]{{\sffamily\fontsize{9}{13}\selectfont #1\par}}
\newcommand{\articletitle}[1]{{\centering\sffamily\bfseries\fontsize{22}{29}\selectfont #1\par}}
\newcommand{\engtitle}[1]{{\centering\western\fontsize{13}{17}\selectfont #1\par}\vspace{6pt}}
\begin{document}
\fontsize{10.6}{16}\selectfont
"""

def render(tree, forms):
    def ins(tokens):
        val=[]
        for tok in tokens:
            kind=tok["t"]; data=tok.get("c")
            if kind=="Str": val.append(escaped(data))
            elif kind in {"Space","SoftBreak","LineBreak"}:val.append(" ")
            elif kind=="Math":
                formula,_=split_number(data[1])
                val.append(r"\inlineformula{"+as_hex(forms[formula])+"}{"+formula+"}")
            elif kind in {"Strong","Emph"}:
                val.append((r"\textbf{" if kind=="Strong" else r"\textit{")+ins(data)+"}")
            elif kind=="Link":
                val.append(r"\href{"+data[2][0].replace("%",r"\%").replace("#",r"\#")+"}{"+ins(data[1])+"}")
            elif kind=="Quoted":
                val.append("“"+ins(data[1])+"”")
            elif kind=="Span":
                val.append(ins(data[1]))
            else:
                raise ValueError("Unrecognized inline element: "+kind)
        return "".join(val)

    blocks=tree["blocks"]; output=[PREAMBLE]; i=0
    while i<len(blocks):
        block=blocks[i]; kind=block["t"]; data=block.get("c",[])
        if kind=="Header":
            title=rawtext(data[2]); 
            if data[0]==1:output.append(r"\articletitle{"+ins(data[2])+"}")
            else:
                heading=r"\paperheading" if data[0]==2 else r"\subheading"
                if data[0]==2 and i+1<len(blocks) and blocks[i+1]["t"]=="Header":
                    output.append(r"\Needspace{8.2\baselineskip}")
                output.append(heading+"{"+escaped(title)+"}{"+ins(data[2])+"}")
        elif kind=="Para" and i==1:
            output.append(r"\engtitle{"+ins(data)+"}")
        elif kind=="Para" and len(data)==1 and data[0]["t"]=="Image":
            path=Path(data[0]["c"][2][0]).with_suffix(".pdf").as_posix()
            cap=blocks[i+1]["c"];i+=1
            width=".82" if "local_global" in path else ".97"
            output.append(r"\par\noindent\begin{minipage}{\linewidth}\centering"+
                "\n"+r"\includegraphics[width="+width+r"\linewidth]{"+path+"}"+
                "\n"+r"\par\raggedright\legendtext{"+ins(cap)+r"}\end{minipage}\par")
        elif kind=="Para" and len(data)==1 and data[0]["t"]=="Math" and data[0]["c"][0]["t"]=="DisplayMath":
            formula,label=split_number(data[0]["c"][1])
            display=r"\displayformula{"+as_hex(forms[formula])+"}{"+formula+"}"
            output.append(r"\begin{equation*}"+"\n"+display+
                          (r"\tag{"+label+"}" if label else "")+"\n"+r"\end{equation*}")
        elif kind=="Para" and rawtext(data).lstrip().startswith("表 ") and i+1<len(blocks) and blocks[i+1]["t"]=="Table":
            tab=blocks[i+1]["c"];i+=1
            head=tab[3][1];rows=[r for b in tab[4] for r in b[3]]
            n=len(tab[2])
            def rowtex(row):
                return " & ".join(ins(tok["c"]) for cell in row[1] for tok in cell[4])+r" \\"
            output.append(r"\par\noindent\begin{minipage}{\linewidth}\legendtext{"+ins(data)+r"}\smallskip"+
                "\n"+r"{\centering\fontsize{9.2}{13}\selectfont\renewcommand{\arraystretch}{1.22}"+
                "\n"+r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}l"+("r"*(n-1))+r"@{}}\toprule"+
                "\n"+"\n".join(rowtex(r) for r in head)+"\n"+r"\midrule"+"\n"+
                "\n".join(rowtex(r) for r in rows)+"\n"+r"\bottomrule\end{tabular*}\par}\end{minipage}\par")
        elif kind=="Para":
            content=ins(data)
            if i+1<len(blocks) and blocks[i+1]["t"]=="Para":
                next_content=blocks[i+1]["c"]
                if len(next_content)==1 and next_content[0]["t"]=="Math" and next_content[0]["c"][0]["t"]=="DisplayMath":
                    if len(rawtext(data))<=110:
                        output.append(r"\Needspace{5.5\baselineskip}")
            if i in (2,3,4,5):
                font=r"\western " if i in (4,5) else ""
                output.append("{"+font+r"\fontsize{9.6}{14}\selectfont "+content+r"\par}")
            elif re.match(r"^\[\d+\]",content):
                # Keep each bibliography entry together if it straddles a page.
                output.append(r"\Needspace{2.8\baselineskip}{\fontsize{9}{13}\selectfont\hangindent=1.8em\hangafter=1 "+content+r"\par}")
            else:
                output.append(content+r"\par")
        else:raise ValueError("Unrecognized block: "+kind)
        i+=1
    return "\n\n".join(output)+"\n\\end{document}\n"

if __name__=="__main__":
    source=(ROOT/"manuscript.md").read_text(encoding="utf-8")
    tree=json.loads(pandoc(["-f","markdown-implicit_figures","-t","json"],source))
    (ROOT/"manuscript.tex").write_text(render(tree,math_texts(tree)),encoding="utf-8")
