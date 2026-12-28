"""Compares docs/paper_uk.tex with paper/paper.tex, paragraph by paragraph: formulas, numbers in the text, references, citations, labels, environments.   python docs/check_translation.py"""
import collections, os, re, sys
here = os.path.dirname(os.path.abspath(__file__)); en, uk = open(os.path.join(here, '..', 'paper', 'paper.tex')).read(), open(os.path.join(here, 'paper_uk.tex')).read()
body = lambda s: s[s.index(r'\begin{abstract}'):s.index(r'\begin{thebibliography}')]; bib = lambda s: s[s.index(r'\begin{thebibliography}'):]
paras = lambda s: [p for p in re.split(r'\n\s*\n', body(s)) if p.strip()]


def items(p):
    p = re.sub(r'\\includegraphics\[[^\]]*\]\{[^}]*\}', '', p).replace('{,}', '.'); c = collections.Counter()
    for m in re.findall(r'\\(?:cite(?:\[[^\]]*\])?|ref|label|begin|end|texttt|url)\{[^}]*\}', p): c[m] += 1
    p = re.sub(r'\\(?:cite(?:\[[^\]]*\])?|ref|label|begin|end|texttt|url)\{[^}]*\}(?:\{@\{\}lcccccc@\{\}\})?(?:\[[^\]]*\])?', ' ', p)
    for m in re.findall(r'\\\[(.*?)\\\]', p, re.S) + re.findall(r'\$([^$]*)\$', re.sub(r'\\\[.*?\\\]', ' ', p, flags=re.S)): c['$' + re.sub(r'\\text\{[^{}]*\}|\s|[,.]$', '', m) + '$'] += 1
    for m in re.findall(r'(?<![\w.])\d+(?:\.\d+)?', re.sub(r'\\\[.*?\\\]|\$[^$]*\$', ' ', p, flags=re.S)): c['number ' + m] += 1
    return c


A, B = paras(en), paras(uk); bad = 0; print('paragraphs', len(A), len(B)); total = 0
for k, (a, b) in enumerate(zip(A, B)):
    x, y = items(a), items(b); total += sum(x.values())
    if x != y: bad += 1; print(f'--- {k}: {a.strip()[:60]!r}\n    only original {dict(x - y)}\n    only translation {dict(y - x)}')
print('items compared', total, '| paragraphs that differ', bad, '| bibliography identical', bib(en) == bib(uk)); sys.exit(bad > 0 or len(A) != len(B))
