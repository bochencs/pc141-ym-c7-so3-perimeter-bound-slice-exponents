"""Build the local YM-C7 paper with pdfLaTeX."""

import re
import shutil
import subprocess
from pathlib import Path

base = Path(__file__).resolve().parent
src = (base / "PROOF.md").read_text()
tex = [
    r"""\documentclass[11pt]{article}
\usepackage[T1]{fontenc}
\usepackage[a4paper,textwidth=164mm,top=23mm,bottom=22mm]{geometry}
\usepackage{amsmath,amssymb,lmodern,microtype,xcolor}
\definecolor{navy}{RGB}{20,52,74}
\definecolor{sea}{RGB}{14,94,106}
\usepackage[colorlinks=true,urlcolor=sea,linkcolor=sea,pdftitle={Screening for the defining representation of lattice SO(3)}]{hyperref}
\allowdisplaybreaks[2]
\setlength{\parindent}{1.15em}
\setlength{\parskip}{1.1pt plus 0.7pt}
\setlength{\emergencystretch}{2.0em}
\setlength{\headheight}{14pt}
\raggedbottom\widowpenalty=10000\clubpenalty=10000
\pagestyle{myheadings}
\begin{document}
\setlength{\abovedisplayskip}{7pt}\setlength{\belowdisplayskip}{7pt}
\markboth{}{\footnotesize\textcolor{navy}{YM-C7 \quad / \quad Screening for lattice SO(3)}}
\thispagestyle{plain}
\noindent{\small\sffamily\color{sea}YM-C7 \quad / \quad LATTICE GAUGE THEORY \quad / \quad 20 DECEMBER 2026}
\par\medskip
\noindent{\LARGE\bfseries\color{navy}Screening for the defining representation of lattice $SO(3)$\par}
\par\medskip"""
]
display = False
table = False
items = False
section = 0
depth = 1
for line in src.splitlines()[2:]:
    if line.startswith("# Supplement "):
        depth = 2
        section += 1
        tex.append(r"\clearpage\phantomsection\pdfbookmark[1]{" + line[2:] + "}{s" + str(section) + r"}")
        tex.append(r"\noindent{\Large\bfseries\color{sea}" + line[2:] + r"\par}\medskip")
        continue
    if line.startswith("### "):
        line = r"\subsection*{\color{navy}" + line[4:] + "}"
    elif line.startswith("## "):
        section += 1
        if line.startswith("## References"):
            depth = 1
        line = (
            r"\phantomsection\pdfbookmark["+str(depth)+"]{"
            + line[3:]
            + "}{s"
            + str(section)
            + (r"}\section*{\color{navy}" if depth==1 else r"}\subsection*{\color{navy}")
            + line[3:]
            + "}"
        )
    if line.startswith("|") and not table:
        tex.append(
            r"\begin{center}\renewcommand{\arraystretch}{1.12}\begin{tabular}{lrrr}\hline"
        )
        table = True
    if line.startswith("|---"):
        line = r"\hline"
    elif line.startswith("|"):
        line = " & ".join(line[1:-1].split("|")) + r"\\"
    elif table:
        tex.append(r"\hline\end{tabular}\end{center}")
        table = False
    if depth==2 and re.match(r"^\d\. ",line):
        line = r"\par\noindent "+line
    if line.startswith("* "):
        if not items:
            tex.append(r"\begin{itemize}")
        line = r"\item " + line[2:]
        items = True
    elif items:
        tex.append(r"\end{itemize}")
        items = False
    if line.startswith("```sh"):
        line = r"\begin{verbatim}"
    elif line.startswith("```"):
        line = r"\end{verbatim}"
    line = re.sub(
        r"\[([^\]]+)\]\((https?://[^)]+)\)",
        lambda match: r"\href{" + match[2] + "}{" + match[1] + "}",
        line,
    )
    line = re.sub(
        r"\[([^\]]+\.py)\]\([^)]+\)",
        lambda match: r"\texttt{" + match[1].replace("_", r"\_") + "}",
        line,
    )
    line = re.sub(r"\*\*([^*]+)\*\*", lambda match: r"\textbf{" + match[1] + "}", line)
    line = re.sub(r"\[([^\]]+)\]\([^)]+\)", lambda m: m[1], line)
    line = line.replace("*all*", r"\emph{all}")
    line = line.replace("*every coordinate plane*", r"\emph{every coordinate plane}")
    line = line.replace("*Perimeter law lower bound for center-neutral Yang–Mills theories*", r"\emph{Perimeter law lower bound for center-neutral Yang–Mills theories}")
    line = line.replace("761039e3179793740c887f16e8b42b4b1579ce6b", r"\texttt{761039e3179793740c887f16e8b42b4b1579ce6b}", 1)
    if line.strip() == "$$":
        line = r"\]" if display else r"\["
        display = not display
    tex.append(line.strip())
tex.append(r"\end{document}")
temp = base / "tmp" / "pdfs"
out = base / "output" / "pdf"
temp.mkdir(parents=True, exist_ok=True)
out.mkdir(parents=True, exist_ok=True)
(temp / "YM-C7-slice.tex").write_text("\n".join(tex))
for _ in range(2):
    with (temp / "run.log").open("w") as f:
        subprocess.run(
            ["pdflatex", "-halt-on-error", "-interaction=nonstopmode", "YM-C7-slice.tex"],
            stdout=f,
            check=True,
            cwd=temp,
        )
shutil.copyfile(temp / "YM-C7-slice.pdf", out / "YM-C7-slice.pdf")
