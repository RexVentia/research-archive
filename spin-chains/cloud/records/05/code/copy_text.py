"""Export the Chinese paragraphs and the original linear TeX formulas for copying."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def group(text, start):
    while text[start].isspace():
        start += 1
    assert text[start] == '{'
    depth = 1
    pos = start + 1
    while depth:
        ch = text[pos]
        if ch == '\\':
            pos += 2
            continue
        depth += (ch == '{') - (ch == '}')
        pos += 1
    return text[start+1:pos-1], pos


def chinese(text):
    pieces = []
    start = 0
    for_it = re.compile(r'\\bi(?![A-Za-z])')
    while (m := for_it.search(text, start)):
        pieces.append(text[start:m.start()])
        _, i = group(text,m.end())
        selected, start = group(text,i)
        pieces.append(chinese(selected))
    pieces.append(text[start:])
    return ''.join(pieces)


def main():
    master = (ROOT/'paper-body.tex').read_text()
    body = master.split(r'\begin{document}',1)[1].split(r'\end{document}',1)[0]
    # The extension sections keep English and Chinese in separate input files.
    body = re.sub(r'\\ifEnglish\\input\{[^{}]+\}\\else(\\input\{[^{}]+\})\\fi', r'\1', body)
    body = re.sub(r'\\input\{([^{}]+)\}', lambda m:(ROOT/m[1]).read_text(),body)
    body = chinese(body).replace(r'\PaperTitle','边界淬火后局域对称性恢复的首次交叉与晚时排序')
    aux = (ROOT/'paper-zh.aux').read_text()
    refs = dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}',aux))
    cites = dict(re.findall(r'\\bibcite\{([^}]+)\}\{([^}]+)\}',aux))
    body = re.sub(r'\\eqref\{([^{}]+)\}',lambda m:'('+refs[m[1]]+')',body)
    body = re.sub(r'\\ref\{([^{}]+)\}',lambda m:refs[m[1]],body)
    body = re.sub(r'\\cite(?:\[([^\]]+)\])?\{([^{}]+)\}',lambda m:'['+', '.join(cites[k] for k in m[2].split(','))+('，'+m[1] if m[1] else '')+']',body)
    body = re.sub(r'\\bibitem\{([^{}]+)\}',lambda m:'['+cites[m[1]]+']',body)
    body = re.sub(r'\\label\{([^{}]+)\}',lambda m:' ['+refs[m[1]]+']' if m[1].startswith('eq:') else '',body)
    body = re.sub(r'\\begin\{figure\}[^\n]*\n\\centering\\includegraphics[^\n]*\n','',body)
    body = re.sub(r'\\begin\{theorem\}\[([^\]]*)\]',r'定理（\1）',body)
    body = body.replace(r'\begin{proof}','证明。').replace(r'\end{proof}','□')
    for env in ('center','figure','theorem','table','tabular','thebibliography'):
        body = re.sub(r'\\(?:begin|end)\{'+env+r'\}(?:\[[^\]]*\])?', '',body)
    body = body.replace('{@{}rcc@{}}','').replace('{@{}rrrrr@{}}','')
    body = body.replace(r'\ifEnglish\else\fontspec{Latin Modern Roman}\fi','参考文献')
    for cmd in ('centering','noindent','smallskip','enspace','clearpage','FloatBarrier','small','LARGE','bfseries','toprule','midrule','bottomrule'):
        body = re.sub(r'\\'+cmd+r'(?![a-zA-Z])', '',body)
    for cmd in ('section','subsection','paragraph','textbf','caption','emph','DOI','url','arxiv'):
        pattern = re.compile(r'\\'+cmd+r'(?=\{)')
        pos = 0
        while (m := pattern.search(body,pos)):
            selected, end = group(body,m.end())
            if cmd in ('section','subsection','paragraph','caption'):
                selected = '\n'+selected+'\n'
            body = body[:m.start()]+selected+body[end:]
            pos = m.start()+len(selected)
    body = re.sub(r'^\s*%[^\n]*','',body,flags=re.M)
    body = body.replace(r'\appendix','附录').replace(r'\vspace{.2em}','').replace('{99}','')
    body = re.sub(r'\\par(?![a-zA-Z])','\n',body)
    body = body.replace('{ 边界淬火后局域对称性恢复的首次交叉与晚时排序\n}', '边界淬火后局域对称性恢复的首次交叉与晚时排序')
    body = re.sub(r'\n[ \t]*\n(?:[ \t]*\n)+','\n\n',body)
    macros = '\n'.join(line for line in master.splitlines() if line.startswith((r'\newcommand{\ket}',r'\newcommand{\bra}',r'\newcommand{\braket}',r'\newcommand{\D}',r'\newcommand{\dt}',r'\DeclareMathOperator{\Tr}',r'\DeclareMathOperator{\artanh}')))
    header = '中文校读文本 · 上下标、矩阵、分式保留为可复制的 LaTeX。图件见 PDF；图注与表格数据见下文。\n\n正文所用宏\n'+macros+'\n\n'
    (ROOT/'中文公式校读.txt').write_text(header+body.strip()+'\n')

if __name__=='__main__':
    main()
