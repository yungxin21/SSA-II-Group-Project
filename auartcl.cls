\ProvidesClass{auartcl}[wrapper to scrartcl for article at AU] % converted uofartcl to auartcl with updated logo.
% Option for AU colors:
\newif\if@aucolor\@aucolorfalse
\DeclareOption{aucolor}{\@aucolortrue}

% All other Options go to KOMA-Script
\DeclareOption*{\PassOptionsToClass{\CurrentOption}{scrartcl}}
\PassOptionsToPackage{bibliography=totoc}{biblatex}
\ProcessOptions\relax

\LoadClass[
  onecolumn,
  12pt,
  numbers=noenddot,       % no dot after figure/table number
  DIV=12                  
]{scrartcl}

%\RequirePackage[top=1.5cm, bottom=2.5cm, left=1.5cm, right=1.5cm]{geometry}

% Define our AU colours:
\RequirePackage{xcolor}
\xdefinecolor{audarkblue}{RGB}{10, 55, 113}
\xdefinecolor{aublue}{RGB}{13, 69, 138}
\xdefinecolor{audarkred}{RGB}{181, 1, 27}
\xdefinecolor{aured}{RGB}{228, 1, 34}
\xdefinecolor{audarkgold}{RGB}{133, 97, 2}
\xdefinecolor{augold}{RGB}{163, 117, 11}
\xdefinecolor{audarkgrey}{RGB}{155, 156, 157}
\xdefinecolor{augrey}{RGB}{179, 179, 181}

\RequirePackage{caption}
\RequirePackage{subcaption}

\if@aucolor%
  \addtokomafont{title}{\color{aublue}}          % title on titlepage
  \addtokomafont{sectioning}{\color{aublue}}     % headlines of the chapters, sections etc. 
  \addtokomafont{pagenumber}{\color{aublue}}     % page number in the footer
  \DeclareCaptionFont{aublue}{\color{aublue}}
  \captionsetup{%
              labelfont={bf,aublue},     % bold label in au colour
              format=plain,               % no indentation under the label
              width=0.9\columnwidth,        % slightly smaller width than text
              font=small,                 % font slightly smaller than text
            }
\fi

% AU logo on top of the titlepage
\titlehead{\centering\includegraphics[height=2cm, trim={0.5cm 1cm 0 0},clip]{images/AU.png}}

\newcommand\theadvisor{}
\newcommand\advisor[1]{\renewcommand\theadvisor{#1}}

\addtokomafont{publishers}{\normalsize}
\addtokomafont{date}{\normalsize}

\publishers{\theadvisor}

\RequirePackage{abstract}
\renewcommand{\abstractnamefont}{\sffamily\large\bfseries\color{aublue}}

