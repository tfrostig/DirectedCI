% Options for packages loaded elsewhere
\PassOptionsToPackage{unicode}{hyperref}
\PassOptionsToPackage{hyphens}{url}
\PassOptionsToPackage{dvipsnames,svgnames,x11names}{xcolor}
%
\documentclass[
  12pt]{article}

\usepackage{amsmath,amssymb}
\usepackage{iftex}
\ifPDFTeX
  \usepackage[T1]{fontenc}
  \usepackage[utf8]{inputenc}
  \usepackage{textcomp} % provide euro and other symbols
\else % if luatex or xetex
  \usepackage{unicode-math}
  \defaultfontfeatures{Scale=MatchLowercase}
  \defaultfontfeatures[\rmfamily]{Ligatures=TeX,Scale=1}
\fi
\usepackage{lmodern}
\ifPDFTeX\else
    % xetex/luatex font selection
\fi
% Use upquote if available, for straight quotes in verbatim environments
\IfFileExists{upquote.sty}{\usepackage{upquote}}{}
\IfFileExists{microtype.sty}{% use microtype if available
  \usepackage[]{microtype}
  \UseMicrotypeSet[protrusion]{basicmath} % disable protrusion for tt fonts
}{}
\makeatletter
\@ifundefined{KOMAClassName}{% if non-KOMA class
  \IfFileExists{parskip.sty}{%
    \usepackage{parskip}
  }{% else
    \setlength{\parindent}{0pt}
    \setlength{\parskip}{6pt plus 2pt minus 1pt}}
}{% if KOMA class
  \KOMAoptions{parskip=half}}
\makeatother
\usepackage{xcolor}
\setlength{\emergencystretch}{3em} % prevent overfull lines
\setcounter{secnumdepth}{5}
% Make \paragraph and \subparagraph free-standing
\makeatletter
\ifx\paragraph\undefined\else
  \let\oldparagraph\paragraph
  \renewcommand{\paragraph}{
    \@ifstar
      \xxxParagraphStar
      \xxxParagraphNoStar
  }
  \newcommand{\xxxParagraphStar}[1]{\oldparagraph*{#1}\mbox{}}
  \newcommand{\xxxParagraphNoStar}[1]{\oldparagraph{#1}\mbox{}}
\fi
\ifx\subparagraph\undefined\else
  \let\oldsubparagraph\subparagraph
  \renewcommand{\subparagraph}{
    \@ifstar
      \xxxSubParagraphStar
      \xxxSubParagraphNoStar
  }
  \newcommand{\xxxSubParagraphStar}[1]{\oldsubparagraph*{#1}\mbox{}}
  \newcommand{\xxxSubParagraphNoStar}[1]{\oldsubparagraph{#1}\mbox{}}
\fi
\makeatother


\providecommand{\tightlist}{%
  \setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}\usepackage{longtable,booktabs,array}
\usepackage{calc} % for calculating minipage widths
% Correct order of tables after \paragraph or \subparagraph
\usepackage{etoolbox}
\makeatletter
\patchcmd\longtable{\par}{\if@noskipsec\mbox{}\fi\par}{}{}
\makeatother
% Allow footnotes in longtable head/foot
\IfFileExists{footnotehyper.sty}{\usepackage{footnotehyper}}{\usepackage{footnote}}
\makesavenoteenv{longtable}
\usepackage{graphicx}
\makeatletter
\def\maxwidth{\ifdim\Gin@nat@width>\linewidth\linewidth\else\Gin@nat@width\fi}
\def\maxheight{\ifdim\Gin@nat@height>\textheight\textheight\else\Gin@nat@height\fi}
\makeatother
% Scale images if necessary, so that they will not overflow the page
% margins by default, and it is still possible to overwrite the defaults
% using explicit options in \includegraphics[width, height, ...]{}
\setkeys{Gin}{width=\maxwidth,height=\maxheight,keepaspectratio}
% Set default figure placement to htbp
\makeatletter
\def\fps@figure{htbp}
\makeatother

\addtolength{\oddsidemargin}{-.5in}%
\addtolength{\evensidemargin}{-.1in}%
\addtolength{\textwidth}{1in}%
\addtolength{\textheight}{1.7in}%
\addtolength{\topmargin}{-1in}
\makeatletter
\@ifpackageloaded{caption}{}{\usepackage{caption}}
\AtBeginDocument{%
\ifdefined\contentsname
  \renewcommand*\contentsname{Table of contents}
\else
  \newcommand\contentsname{Table of contents}
\fi
\ifdefined\listfigurename
  \renewcommand*\listfigurename{List of Figures}
\else
  \newcommand\listfigurename{List of Figures}
\fi
\ifdefined\listtablename
  \renewcommand*\listtablename{List of Tables}
\else
  \newcommand\listtablename{List of Tables}
\fi
\ifdefined\figurename
  \renewcommand*\figurename{Figure}
\else
  \newcommand\figurename{Figure}
\fi
\ifdefined\tablename
  \renewcommand*\tablename{Table}
\else
  \newcommand\tablename{Table}
\fi
}
\@ifpackageloaded{float}{}{\usepackage{float}}
\floatstyle{ruled}
\@ifundefined{c@chapter}{\newfloat{codelisting}{h}{lop}}{\newfloat{codelisting}{h}{lop}[chapter]}
\floatname{codelisting}{Listing}
\newcommand*\listoflistings{\listof{codelisting}{List of Listings}}
\makeatother
\makeatletter
\makeatother
\makeatletter
\@ifpackageloaded{caption}{}{\usepackage{caption}}
\@ifpackageloaded{subcaption}{}{\usepackage{subcaption}}
\makeatother


\ifLuaTeX
  \usepackage{selnolig}  % disable illegal ligatures
\fi
\usepackage[]{natbib}
\bibliographystyle{agsm}
\usepackage{bookmark}

\IfFileExists{xurl.sty}{\usepackage{xurl}}{} % add URL line breaks if available
\urlstyle{same} % disable monospaced font for URLs
\hypersetup{
  pdftitle={Title},
  pdfauthor={Author 1; Author 2},
  pdfkeywords={3 to 6 keywords, that do not appear in the title},
  colorlinks=true,
  linkcolor={blue},
  filecolor={Maroon},
  citecolor={Blue},
  urlcolor={Blue},
  pdfcreator={LaTeX via pandoc}}




\newcommand{\anon}{1}

%set the key \texttt{anon} to ``0'' to hide the authors and acknowledgements,
%  producing the required anonymized version.
%Set the key \texttt{anon} to ``1'' to produce the manuscript with author details and
% acknowledgments.
%%%%%%%%%%%%%%%%%% above from template file %%%%%%%%%%%
%\documentclass[12pt]{article}
%\usepackage{amsmath}
%\usepackage{amssymb}
\usepackage{amsthm}
\usepackage{graphicx,psfrag,epsf}
\usepackage{enumerate}
\usepackage{natbib}
\usepackage{svg}
\usepackage{url} % not crucial - just used below for the URL
\usepackage{multirow}
\usepackage{authblk}
\usepackage{hyperref}
\usepackage{cleveref}
\usepackage{algorithm}
\usepackage{algpseudocode}
%\pdfminorversion=4
% NOTE: To produce blinded version, replace "0" with "1" below.
\newcommand{\blind}{1}

% % DON'T change margins - should be 1 inch all around.
% \addtolength{\oddsidemargin}{-.5in}%
% \addtolength{\evensidemargin}{-.5in}%
% \addtolength{\textwidth}{1in}%
% \addtolength{\textheight}{-.3in}%
% \addtolength{\topmargin}{-.8in}%

\newcommand{\Ic}{\mathcal{I}^c}
\newcommand{\Imar}{\mathcal{I}}
\newcommand{\Ac}{\mathcal{A}^c}
\newcommand{\Am}{\mathcal{A}}
\newcommand{\q}{q_0}
\newcommand{\Fc}{F^c_\theta}
\newcommand{\ns}{std}%{\mathcal{A}-\mathrm{srt}}
\newcommand{\pp}{dp\ensuremath{^+} }
\newcommand{\mI}{\ensuremath{\mathbb I}}
\newcommand{\mE}{\ensuremath{\mathbb E}}
\newcommand{\mP}{\ensuremath{\mathbb P}}
\newcommand{\mR}{\ensuremath{\mathbb R}}

\newcommand{\rh}[1]{\textcolor{red}{rh: #1 }}
\newcommand{\tf}[1]{\textcolor{blue}{tf: #1 }}

\newtheorem{theorem}{Theorem}[section]
\newtheorem{lemma}[theorem]{Lemma}
\newtheorem{corollary}[theorem]{Corollary}
\newtheorem{proposition}[theorem]{Proposition}
\newtheorem{definition}[theorem]{Definition}
\newtheorem{remark}[theorem]{Remark}

%\newenvironment{proof}{\paragraph{Proof:}}{\hfill$\square$}

\begin{document}
\input{../validation/generated/directedci_macros.tex}

%\bibliographystyle{natbib}
\def\spacingset#1{\renewcommand{\baselinestretch}%
{#1}\small\normalsize} \spacingset{1}

% \def\spacingset#1{\renewcommand{\baselinestretch}%
% {#1}\small\normalsize} \spacingset{1}


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

\if1\anon%blind
{
 \title{\bf Direction Preferring Confidence Intervals}
 \author[1]{ Tzviel Frostig}
 \author[2]{Orestis A. Panagiotou}
 \author[1]{ Yoav Benjamini}
 \author[1]{ Ruth Heller}
 \affil[1]{ Department of Statistics and Operations Research, Tel Aviv University, Tel Aviv 6997801, Israel}
 \affil[2]{FDA? Brown? }

 \maketitle
} \fi

\if0\blind
{
 \bigskip
 \bigskip
 \bigskip
 \begin{center}
  {\LARGE\bf Direction Preferring Confidence Intervals}
\end{center}
 \medskip
} \fi

\bigskip

%%%% Tasks December 16:
% 1. Change shortest to A-srt. DONE.
% 2. See if can add zoom in for plots in figure 2 on the most relevant parts.
% 3. ensure that CIs types have the same colors consistently across the simulations.
% 4. find if there is unequal confidence interval
% 5. Read Bioequivalence Trials, Intersection–Union Tests and Equivalence Confidence Sets
% 6. Write that the procedure is a generalization of MP. With a uniform improvement. Write in Section 3. Done.
% 7. Imporove the caption of table 1, the values of Y closest to 0 for which XXX. Done.
% 8. Add assumptions for the proofs.
% 9. Write everything on the PP when comparing FCR and conditional CIs
% 10. Add PP CIs FCR in Figure 6.


\begin{abstract}
Confidence intervals (CIs) are fundamental in statistical analysis, providing range estimates for unknown parameters. We introduce direction-preferring CIs that prioritize inference for parameters with a specific sign (e.g., positive sign). Unlike previous methods of constructing CIs, our intervals are based on the inversion of acceptance regions that differ for positive and negative parameters, in order to enhance the probability of determining the sign in the preferred direction. Exact acceptance-region inversions have standard coverage; the reported two-bound interval is their convex hull and therefore has at least standard coverage when the exact inversion is disconnected.
We apply our suggestion in the typical context that multiple parameters are considered, but  only some of the constructed CIs  are of interest, e.g.,
%Such intervals can be particularly useful in modern application where selection takes place,
 when CIs are reported only for the subset of parameters that are found significant in a test of the null hypothesis that the parameter equals zero.
%e.g., when CIs are reported only for the subset of the parameters that came out significant in a test that the parameter is not zero. %It is necessary to account for selection in order to guarantee that the false coverage rate (FCR), i.e., the expected non-covering CIs among the selected,  is at most the nominal level $\alpha$. The standard method of \cite{benjamini2005false} for controlling the FCR is to build the CIs at level $\alpha$ times the fraction selected. We further suggest
This leads us to suggest direction-preferring CIs with false coverage rate (FCR) control, as well as conditional direction-preferring CIs that adjust for selection by conditioning on the selection event. The conditional CIs provide a stronger coverage guarantee than mere FCR control: following selection, the probability of non-coverage is at most $\alpha$ for each selected parameter.
We compare the two selection adjustment methods in theory and using numerical experiments. Specifically, we show that using the method of \cite{benjamini2005false} we achieve higher power for sign determination than using the conditional approach, but the conditional approach controls the marginal false coverage rate (mFCR) under any dependency among the test statistics.
\end{abstract}

\noindent%
{\it Keywords:} conditional confidence intervals, false coverage rate, multiple hypothesis testing, selective inference
\vfill

\newpage
\spacingset{1.45} % DON'T change the spacing!



\section{Introduction}

%\subsection{Background}

Confidence intervals (CIs) have gained newly emphasized role across scientific applications, sometimes replacing p-values or formal hypotheses testing. In such cases CIs are expected to answer solely the challenges of reporting the results of clinical trials or observational studies. \cite{tukey1991philosophy} lists three questions, in order of importance, to be answered sequentially about a parameter within the limit of acceptable uncertainty. i) what is the direction of the effect? ii) what is the minimal effect size? iii) what is the maximal effect size? He then turns to the use of confidence intervals (CIs) to answer these questions. If the sign of the effect (positive or negative) is indeterminable, a short two-sided interval is preferable. Conversely, if the sign is clear (suppose that it is positive), the lower end of the CI helps assess the minimal effect, ideally being as far from zero as possible. The upper end of the interval, though less critical, estimates the maximal effect and should certainly be finite and not too far away. The main thrust of that work by Tukey was to design CIs when multiple parameters are considered. Addressing multiplicity requires the inflation of the CIs' lengths which come at the expense of sign-determination. While Tukey's statement of the three goals have appealed to many, the compromises he designed have not received much attention to date. How to compromise between sign determination, minimal effect size and length, while facing multiplicity, is the subject of this work.

The standard method for constructing a (single) CI for a location family is to invert acceptance regions for testing the parameter. The acceptance regions are equivariant if their shape does not depend on the value of the parameter tested. Inverting equivariant acceptance regions results in a CI that is also equivariant, having the same shape around the estimate for any value of the estimate, and thus a fixed length regardless of the potential for sign determination .
Non-equivariant acceptance regions allow the designer to weight differently Tukey's goals, extending the length of the CI in exchange for better sign determination or vice-versa \citep{pratt1961length, hayter1994relationship, benjamini1996nonequivariant}.

The non-equivariant methods used for building CIs typically treat both directions of inference reflectively, i.e., if two estimators turned out to be the same with opposite signs, one CI was the exact reflection of the other. For an asymmetric treatment, a simple method is to use asymmetric equivariant CIs, that split the $\alpha$ unequally for the lower and upper bounds.
%We show in Figure \ref{fig:comparing_equi} and \S~\ref{sect:comp_equivariant} that our novel non-equivariant direction-preferring CIs can be much shorter, in the preferred direction, than the asymmetric equivariant CIs.
We consider here the advantage offered by constructing acceptance regions in the preferred direction that are shorter than the acceptance regions in the non-preferred direction. In particular, compared with asymmetric  equivariant CIs, the direction preferring CIs are substantially shorter (see details in \S~\ref{sect:comp_equivariant}).  In addition, we examine the performance of these direction preferring CIs when combined with adjustment for multiple inferences.

For constructing CIs for the selected parameters from the larger family of hypotheses, rather than using the familywise error rate (even at a reduced level per Tukey's compromise), we can use the concept of the false coverage rate (FCR) of \cite{benjamini2005false}, which is the expected proportion of non-covering intervals over the selected.
Their suggested way of constructing CIs can be used with any selection method, as long as the method constructed at level $\alpha$ has coverage at least $1-\alpha$, and is monotone in $\alpha$ (i.e., for all $0<\alpha<\alpha'<1$, the CI at level $\alpha$ contains that at level $\alpha'$, see \citealt{weinstein2020selective} for details and examples).

Another way is to condition on the parameter being selected according to a specified selection criteria, and report the CI conditional on being selected. The procedure that reports the conditional CIs selected also controls the FCR, see \cite{weinstein2013selection}.%,weinstein2020selective}.

We will apply these two methods in conjunction with the new direction-preferring intervals. In particular, the confidence intervals proposed here aim to balance the conflicting goals inherent in the analysis of secondary outcomes in medical research, discussed in \S~\ref{subsec:intro-motivation}.

%\subsection{Our main contributions}\label{subsec:intro-contributions}
Our main contributions are the following:
\begin{itemize}
  \item \textbf{Marginal Direction-Preferring CIs.}
We propose CIs with a preferred direction (e.g., positive) that offer improved sign-determination power, shorter lengths, and more accurate effect size estimation in the preferred direction, while still allowing detection of non-preferred (e.g., negative) signals. This is achieved by inverting acceptance regions that are longer for the non-preferred direction than for the preferred direction.
 \item \textbf{Conditional Direction-Preferring CIs.}
 We propose conditional CIs with a preferred direction that share the building stones of the marginal CIs. These can be used for secondary or exploratory outcomes that were not pre-registered.
\item \textbf{Multiple Direction-Preferring CIs.}
We address the problem of constructing direction-preferring CIs for selected parameters. We suggest methods for adjusting for selection by reducing the level in which the marginal direction-preferring CIs are constructed so the FCR is controlled or through conditional coverage.
%; we prove that conditional CIs control the marginal false coverage rate (mFCR), under any dependency structure; we demonstrate scenarios where the approach in \cite{benjamini2005false} fails to control the mFCR, highlighting the advantages of conditional CIs for test statistics with unknown dependence;
\item \textbf{Comparing multiple Direction-Preferring CIs.}
We show that conditional CIs will have on average less power to determine the sign compared to the approach in \cite{benjamini2005false}. However, their theoretical guarantee is stronger, and their construction is unaffected by the number of parameters initially considered, unlike the approach in \cite{benjamini2005false}.
\end{itemize}

\subsection{Motivating application: Secondary outcomes in clinical trials}\label{subsec:intro-motivation}

The development of our CIs is motivated by the newly emphasized role of CIs in medical applications. Sometimes, CIs are expected to answer solely the challenges of reporting the results of clinical trials or observational studies. The interest primarily lies in whether the treatment is beneficial, and then in quantifying its minimal and maximum level of efficacy, while it is still of value to offer some quantitative assessment if the treatment is not beneficial.%\citep{bohrer1979multiple}.
It is also rarely the case that only one measure of efficacy is considered in medical research, raising the second challenge of multiplicity. As a first step to address the challenge, these multiple outcomes are typically classified into very few primary outcomes and numerous secondary outcomes.

The "New guidelines for reporting results" in the New England Journal of Medicine (NEJM) and their discussion starting with the editorial \citep{harrington2019new} offer an important example of the trend we described.
For the primary outcomes the requirement is to report two-sided CIs to convey effect sizes and the uncertainty involved, and to report p-values and adjust for multiplicity when performing formal tests.
For the secondary outcomes, if no protocol or prespecified analysis plan exists for addressing the multiplicity issue, the requirement is to report only two-sided 95\% confidence intervals, with no p-values or formal testing \citep{harrington2019new}.

As an illustration of their recommendation to report only nominal 95\% confidence intervals, \cite{harrington2019new} discuss the VITAL trial \citep{Manson2019MarineN3VITAL}, a large randomized study of the potential health benefits of fish-oil (marine $n-3$) supplementation.
For the two predefined primary outcomes, both p-values and marginal 95\% confidence intervals were reported. There were 22 secondary outcomes as counted by \cite{harrington2019new} for which only 95\% confidence intervals were reported. Even though some p-values of secondary outcomes were below 0.05, they were not reported, per the new guidelines. We shall use this example throughout the paper to demonstrate and compare the different CIs proposed and discussed.

Revisiting \cite{Manson2019MarineN3VITAL}, we noticed that the authors admit in the summary that the results do not show the usefulness of fish-oil supplement.
Still, they highlighted in their discussion one secondary outcome, myocardial infraction, for which the 95\% CI excluded the value of no effect, stating that the risk ``was lower in the $n-3$ group than in the placebo group". The results of this trial were later discussed in a meta-analysis. \cite{Wu2019DietaryFatsCardiometabolic} cited as evidence that $n-3$ fatty acid supplementation reduces the risk of the 4 secondary outcomes whose $95\%$ CIs exclude the value of no effect. These statements ignore the data-driven selection of outcomes.

This illustrates the problem in the new guidelines regarding the reporting of secondary outcomes: in practice, analysts typically focus on the subset of secondary outcomes whose CIs exclude the value of no-effect, even if not in a formal way. This data‐driven selection undermines the nominal guarantee. Although 95\% CIs ensure an average non-coverage rate of 5\% across all outcomes, conditioning on selection—i.e., considering only those CIs that exclude the null—yields a much higher non-coverage probability. So the effect of selection cannot be ignored when reporting CIs.

Responding to the guidelines, \cite{Betensky} demonstrated that almost all multiple testing methods control the increased error from multiple testing if the treatment has no advantage at all over the control. Therefore, lack of pre-specification of a method should not be a problem for requiring a multiple comparisons adjustment. In his answer, \cite{harrington2019reply} defended the dropping of p-values and multiplicity adjusted testing, arguing that the control of familywise error rate over all endpoints will reduce the power of the primary test to discover the treatment effect, and that the family of secondary outcomes may include some which were not defined prior to the study, hindering the use of the current multiplicity adjustments that require a predefined family of endpoints. \rh{the last point is not clear. I now explain. Is it clear? }.

What comes out of the above demonstration and discussion of the analysis of secondary outcomes is that:

(i) The analysts and their readers are interested in the two-sided CIs for the most interesting results, which correspond to the estimates that avoid the no-effect value;

(ii) Addressing multiplicity is considered important in face of such selection,
but possibly not as much as it is for the primary endpoints;

(iii) The importance of being able to keep power to detect an effect in the direction of improvement.

We thus see that these are essentially the issues that occupied \cite{tukey1991philosophy} as discussed in the opening section, with the added emphasis on a pre-defined direction. Added to these is,

(iv) The need to address outcomes that had not been specified in the formal analysis protocol before viewing the results of the study. %\rh{maybe elaborate: an outcome that has not been included in the list of the prespecified analysis plan, but that prior to analyzing the data has generated enough interest so that the analyst may be interested in reporting its CI?}

Addressing the concern about selective inference, \cite{benjamini1998confidence} used the simultaneous approach to offer better separation from zero while ensuring simultaneous coverage.
Still, the improvements in sign determination and separation from zero was mainly useful for a small number of parameters, so these may be more relevant to the analysis of primary endpoints.


%We shall use these two methods in conjunction with the new marginal intervals. The CIs we offer here try to balance these conflicting goals of the secondary outcomes challenge, but of course have more general relevance.
%This concern has been partially addressed in multiple parameter testing, for achieving more powerful procedures \citep{bauer1986multiple, Heller_2023}. In this work we take a similar approach with CIs, where it is most important to determine one direction.

The rest of the manuscript is organized as follows. In \S~\ref{sec-generalized-marginal} and \S~\ref{sec-conditional}, we present the marginal and conditional direction-preferring confidence intervals, provide a qualitative comparison with other relevant methods for constructing confidence intervals, and illustrate their application to the 22 secondary outcomes in the study of \cite{Manson2019MarineN3VITAL}.
 In \S~\ref{sec-single-comparison} we provide  detailed numerical experiments. In \S~\ref{sect:selected_paramters} we construct direction-preferring CIs following selection, and compare the conditional and non-conditional approach theoretically as well as numerically. In \S~\ref{sect:real_example} we apply our suggested methodology to the SURPASS-CVOT cardiovascular outcomes trial for additional illustration, and in \S~\ref{sect:disc} we conclude with final remarks.



%One reason cited by \cite{harrington2019new} against correcting for multiplicity is the loss of sign determination. Figure \ref{fig:manson} illustrates this: under the most severe criterion, the Bonferroni correction, all resulting confidence intervals (CIs) become much wider and cover the null value. In contrast, applying the method of \cite{benjamini2005false} for FCR control at the 0.05 level to the four selected outcomes (the selected were those that had nominal 95\% CIs that do not cover the null value) still allows some sign determination. Using the adjusted standard two-sided CIs, we can conclude a benefit for one outcome; using the adjusted partially predictive (PP) CIs, we can conclude a benefit for three of the four outcomes.

%PP CIs are particularly suitable for this setting. When fish oil consumption is indeed beneficial, it is important to quantify the magnitude of the reduction in risk. If it is not beneficial, however, the precise quantification is less important. PP CIs are superior to standard two-sided CIs in this context: when the estimated effect is above the null value, the standard CIs are at least as long as the PP CIs, and their bound near the null is less informative. Although PP CIs may be longer than standard two-sided CIs when the estimated effect lies below the null value, both methods lead to the same conclusion of no benefit. Thus, this limitation has little practical consequence.

%This example shows that by choosing multiplicity adjustments carefully, meaningful sign determination can be retained. Moreover, it highlights that constructing PP CIs can yield more informative conclusions than standard two-sided CIs.





%\begin{figure}
% \centering
%  \centering
% \includegraphics[width=1\textwidth,height=9cm{images/figrealdatMarginalonly.png}
% \caption{TBA}\label{fig:manson}
%\end{figure}



\section{Generalized Marginal Confidence Intervals}\label{sec-generalized-marginal}

%\section{Preliminaries} \label{sect:setup}

Let $Y$ be our point estimate for the location parameter $\theta$. Throughout the paper we assume that $Y$ follows a location family distribution, i.e., $F_\theta(Y) = F(Y - \theta)$, where $\theta \in \mathcal{R}$ and $F_\theta$ is the cumulative distribution function of $Y$.
For simplicity, we assume that $F_\theta$ is a symmetric unimodal distribution. With slight adjustments, the CIs presented can be modified to accommodate other types of distributions as well. Let $f_\theta(y)$ and
$q_\theta(1 - \alpha)$ be, respectively, the density and the $1-\alpha$ quantile of $Y$, $q_\theta(\alpha) = \left( F_{\theta}\right)^{-1}(\alpha)$. To simplify notation, we denote by $q_{p} = q_0(p)$.

We consider methods to construct a $1-\alpha$ confidence interval for $\theta$ by inverting acceptance regions of level $\alpha$ hypotheses tests. Let $\Am(\tau; \alpha)$ be the acceptance region for testing $H_0: \theta = \tau$ at significance level $\alpha$. The confidence region constructed by inverting the acceptance region \citep{lehmann1986testing} at confidence level $1 - \alpha$ is $$ \Am^{-1}(Y; \alpha) = \{ \theta : Y \in \Am(\theta; \alpha)\}. $$
When $\Am^{-1}$ is disjoint, the confidence intervals are taken as the convex hull of $\Am^{-1}$, denoted by $\Imar (Y;\alpha)$, or simply $\Imar$ when the meaning is clear. %In \S~\ref{subsec-review-marginal} and \S~\ref{sec-conditional} we review, respectively, methods for constructing CIs without and with selection.

\subsection{Review of standard and modified Pratt CIs}\label{subsec-review-marginal}
\cite{pratt1961length} showed that the expected length of a $1-\alpha$ CI at the true parameter value $\theta$ is equal to the probability  of $Y$ being in the acceptance region of a level $\alpha$ test of the null hypothesis that the parameter value is (the false value) $\tau, $ integrated over $\tau \neq \theta$:
\begin{equation}
\mE_{\theta}\left(|\mathcal I(Y; \alpha)|\right) = \int_{\tau\neq \theta}\mP_{\theta}(Y\in \mathcal A(\tau; \alpha))d\tau.\label{eq-pratt-identity}
\end{equation}
Therefore, for a specific parameter value the best approach is to construct acceptance regions that provide the most powerful test, but these regions vary with the null parameter value $\tau$. For example, for $\theta=0$, the most powerful test of the null hypothesis that the parameter value is $\tau$ is one-sided, but it points in opposite directions for  $\tau>0$ and for $\tau<0$.

A natural approach to consider is the shortest (uniformly most powerful unbiased) region,  defined as $\Am_{\ns}(\theta) = \{y: f_\theta(y) \geq \xi \}$, where $\xi$ is the maximum value ensuring that $ \mathbb{P}_{\theta}(Y \in \Am_{\ns}(\theta)) = 1 - \alpha$.
%In a marginal setting, when considering only a single parameter without selection, the shortest acceptance region is the standard acceptance region for
For a symmetric unimodal distribution, it is represented as$$ \Am_{\ns}(\theta ; \alpha) = (\theta-q_{1 - \alpha / 2}, \theta+ q_{1-\alpha / 2}).$$ %For simplicity we assume that $F$ is a symmetric unimodal distribution, but the results are applicable to non-symmetric distributions as well.
Inverting the acceptance region results in the standard shortest confidence interval, \begin{equation} \label{eq:ci_standard}
\Imar_{\ns}(Y;\alpha) = (Y - q_{1-\alpha / 2}, Y + q_{1 - \alpha / 2}),
\end{equation}

% We refer to this CI as the $\Am$-shortest since it is based on inverting the shortest acceptance region for unimodal distributions. The $\Am$-shortest CI is an example of an equivariant CI. Our novel suggestion in \S~\ref{sect:direction_ci} can have shorter CIs in the preferred direction, as demonstrated in Figure \ref{fig:all_ci_ar}.

%In contrast, the modified Pratt (MP) CI is a non-equivariant CI \citep{benjamini1998confidence}.
%Using Another natural approach is to seek CIs that are good at determining the sign of the parameter.

Interested in a CI of minimal length when the parameter is at 0 \cite{pratt1961length} further used the identity in \eqref{eq-pratt-identity} for this purpose. These CIs turn out to be equivalent to Neyman's three-decisions rule that determine the sign when $|Y| > q_{1-\alpha}$. Alas, these CIs grow in length as they get further from zero, with no limit. \cite{benjamini1998confidence} pointed out that this property is unattractive, as did Pratt himself and they suggested instead the modified Pratt (MP) CIs that have better sign determination than the standard CIs with finite length that is bounded.
The idea behind the MP CI is to allow the inflation of up to $r$ in the acceptance region length (compared to the standard CI) for better sign determination. Specifically, compared to the shortest acceptance region: for $\theta>0$, the lower bound of the acceptance region is higher; for $\theta<0$, the upper bound of the acceptance region is lower, see Figure \ref{fig:all_ci_ar}.
 For brevity, a formal description of the CI is deferred to Appendix \ref{sect:description_full}
 .%in order to allow for the acceptance region bound that determines the sign (i.e., for $\theta > 0$ the lower bound, and for $\theta < 0$ the upper bound), to grow further from $0$. %The inflation can viewed as distributing the miss-coverage error different between the CI ends, $\beta_- + \beta_+ = \alpha$.
%For example, in Figure \ref{fig:all_ci_ar}: for $\theta > 0$, the lower bound of the MP acceptance region is higher than that of the shortest acceptance region, while for $\theta < 0$, the upper bound of the MP acceptance region is lower.
%This results in better sign determination, as illustrated %(i.e., whether $\theta \leq 0$, or $\theta \geq 0$) as evident
%in Table \ref{tab:crit_vals}: for $Y \sim N(\theta, 1)$ the MP CI determines $\theta \leq 0$ when $Y < -1.65$, while the $\Am$-shortest achieves this for $Y < -1.96$.




\subsection{Direction Preferring Confidence Intervals} \label{sect:direction_ci}


The confidence intervals discussed in \S~\ref{subsec-review-marginal} treat positive and non-positive parameters symmetrically. We now introduce direction-preferring confidence intervals, which allow analysts to construct CIs reflecting a predisposition toward the sign of the parameter. For clarity, we focus on direction-preferring CIs in the positive direction; the construction in the negative direction follows analogously by reversing the roles of positive and negative $\theta$.

The predisposition is defined as follows: when $\theta > 0$, the analyst seeks higher power to detect that the parameter value is positive and a CI that is as short as possible;  when $\theta \leq 0$, by contrast, the analyst allows for a longer CI, provided it reliably excludes positive values (i.e., establishes $\theta \leq 0$).

% The above mentioned CIs treat positive and non-positive parameters symmetrically. Next, we shall introduce new direction-preferring confidence intervals that allow analysts to construct CIs based on a predisposition towards the sign of the parameters.
% For simplicity, we will discuss positive-preferring CIs, as adapting them to be negative-preferring is straightforward by reversing the roles of the negative and positive $\theta$. The predisposition is in the sense that, for positive $\theta$, the analyst wishes to have higher power for positive determination ($\theta > 0$) and as tight a CI as possible. Conversely, for negative $\theta$, the analyst will be content with positive sign exclusion ($\theta \leq 0$) and a longer CI.

% We show how to construct such direction-preferring CIs for both the marginal and conditional setting. In both cases the parameter $r$ controls the inflation of the acceptance region for $\theta \leq 0$. It is set according to the analyst's sensitivity to inflation of the CI length for $Y < 0$. In section \ref{sect:choose_r} we show that there is a reasonable default choice for $r$.

Since we invert acceptance regions to construct the CI, the interval will be entirely above zero only if the observed value $Y$ is above the largest upper bound on the acceptance region for non-positive parameters.
%From Pratt's identity \eqref{eq-pratt-identity}, it is clear that if we want
% a shorter CI (in expectation) than the standard one when the true parameter value is $\theta>0$,
For best positive-sign determination, we should thus modify the acceptance region when testing that the value is $\tau\leq 0$ to be one sided (so that the upper bound of the acceptance region is the lowest possible, while still guaranteeing that the probability of being in the acceptance region is $1-\alpha$). The acceptance region is therefore:
\[
\mathcal A_{\pp}(\tau; \alpha) =
\begin{cases}
\mathcal A_{\ns}(\tau; \alpha) & \text{if } \tau>0,\\[6pt]
\bigl(-\infty,\tau+q_{1-\alpha} \bigr) & \text{if } \tau\leq 0.
\end{cases}
\]

The resulting CI is:
\[
\mathcal I(Y; \alpha)=
\begin{cases}
\bigl[ Y - q_{1-\alpha/2},\; Y + q_{1-\alpha/2} \bigr], & \text{if } Y > q_{1-\alpha/2},\\[6pt]
\bigl( 0,\; Y + q_{1-\alpha/2} \bigr], & \text{if } q_{1-\alpha} < Y \le q_{1-\alpha/2},\\[6pt]
\bigl[ Y - q_{1-\alpha},\; \max\{0,\; Y + q_{1-\alpha/2}\} \bigr], & \text{if } Y \le q_{1-\alpha}.
\end{cases}
\]

Compared with $\mathcal I_{std}(Y; \alpha)$, the main advantage is that we obtain a shorter CI while still achieving positive sign determination for $q_{1-\alpha} < Y \leq q_{1-\alpha/2}$. The trade-off is that for $Y \leq q_{1-\alpha}$ the CI becomes longer, with its length increasing as $Y$ decreases. To address this limitation, following \cite{benjamini1998confidence}, we constrain the maximum length of CIs that are entirely non-positive by relaxing the criterion for positive sign determination to apply only when $Y > q_{1-\alpha+\epsilon}$.
%\subsection{Positive preferring marginal CI}
% The proposed CIs are based on a generalization of the MP CIs suggested by \cite{benjamini1998confidence}. The inflation of the suggested acceptance regions is determined by $r_+$ for positive $\theta$, and $r$ for negative $\theta$. When $r=r_+$ we obtain the standard MP acceptance region.
Furthermore, for sufficiently negative parameter values, no inflation is applied to the acceptance regions. Consequently, for sufficiently small values of $Y$, the resulting CI aligns with the standard CI. %, yielding shorter intervals compared to the MP CI.
% Building on this generalization, we propose direction-preferring CIs, focusing for simplicity on the positive-preferring case. In the MP acceptance regions, inflation is symmetric for both signs and absent when $\theta = 0$. In contrast, the direction-preferring CIs use asymmetric inflation, with $r > 1$ and $r_+ = 1$ in the positive-preferring scenario.
%Furthermore, unlike \cite{benjamini1998confidence}, the acceptance region does not revert to the shortest one when $\theta = 0$ but is constructed in the same manner as for negative $\theta$. The inversion of this acceptance region results in CIs that are more powerful in determining the sign of a positive parameter ($\theta>0$) compared to the $\Am$-shortest CI. They both have the same power in determining the sign of a non-positive parameter. These intervals are shorter than both the $\mathcal{A}_m$–shortest CI and the MP CI when the parameter is positive ($\theta>0$), and longer when the parameter is non-positive ($\theta\le 0$).
% A general approach to construct positive preferring acceptance regions is given by \cref{algo:pp_acceptance}. Constructing confidence intervals requires inverting these acceptance regions.


% \begin{algorithm}
% \caption{Constructing a PP Acceptance Region}
% \begin{algorithmic}[1]\label{algo:pp_acceptance}
%     \State \textbf{Input:} significance level $\alpha$, adjustment parameter $r_{-}$, parameter $\theta$
%     \State \textbf{Output:} PP acceptance region $\mathcal{A}_{pp}$
%     \vspace{0.3em}

%     \State Compute $\tilde{\theta}$ such that
%     \[
%       \sup \mathcal{A}_{\ns}(\tilde{\theta}; \alpha) = 0
%     \]

%     \If{$\theta \in (\tilde{\theta}, 0]$}
%       \State Find $\beta_{-} \in (0, \alpha/2)$ such that
%       \[
%         r_{-} \Am_{\ns}(\theta ;\alpha) = \sup \mathcal{A}_{\ns}(\theta; \alpha - \beta_{-}) \;-\; \inf \mathcal{A}_{\ns}(\theta; \beta_{-})
%       \]
%       \State Set
%       \[
%         \mathcal{A}_{pp} = \Bigl(\inf \mathcal{A}_{\ns}(\theta; \beta_{-}), \; \sup \mathcal{A}_{\ns}(\theta; \alpha - \beta_{-})\Bigr)
%       \]
%     \Else \; ($\theta < \tilde{\theta}$ or $\theta > 0$)
%       \State Set $\mathcal{A}_{pp} = \mathcal{A}_{\ns}(\theta; \alpha)$
%     \EndIf

%     \State \Return $\mathcal{A}_{pp}$
% \end{algorithmic}
% \end{algorithm}

The direction-preferring acceptance region (in the positive direction), $\Am_{\pp}$, is therefore as follows for $\epsilon\in (0, \alpha/2)$:
\begin{equation} \label{eq:acceptance_amp}
\mathcal A_{\pp}(\theta; \alpha)=
\begin{cases}
\bigl( \theta - q_{1-\alpha/2},\; \theta + q_{1-\alpha/2} \bigr) & \text{if } \theta > 0,\\[6pt]
\bigl( \theta - q_{1-\epsilon},\; \theta + q_{1-\alpha+\epsilon} \bigr) & \text{if } -q_{1-\alpha/2} < \theta \le 0,\\[6pt]
\bigl( \theta - q_{1-\alpha/2},\; \theta + q_{1-\alpha/2} \bigr) & \text{if } \theta \le -q_{1-\alpha/2}.
\end{cases}
\end{equation}

The resulting convex-hull CI, including its endpoint topology, is generated from the validated regime specification:
\input{../validation/generated/dp_marginal_equation.tex}

Our positive preferring CI has the following important advantages over the standard CI: it has improved sign determination for $q_{1-\alpha+\epsilon} < Y \le q_{1-\alpha/2}$, and a more informative lower bound for $0 < Y \le q_{1-\alpha+\epsilon}$. The price is arguably minimal for applications that care most about interval estimation in the positive direction: $\mathcal I_{\pp,\epsilon}(Y)$ is only non-positive whenever $\mathcal I_{\ns}(Y)$ is strictly negative for $-q_{1-\epsilon}<Y\le -q_{1-\alpha/2}$, and it is longer than $\mathcal I_{\ns}(Y)$ only for $-q_{1-\alpha/2}-q_{1-\epsilon}<Y\le -q_{1-\alpha/2}. $
%. The positive-preferring acceptance region in the marginal setting is,
% \begin{equation} \label{eq:acceptance_amp}
% \Am_{pp}(\theta; r, \alpha)=
% \begin{cases}
% \begin{aligned}
% & (\theta - \q(1 - \alpha / 2), \theta + \q(1 - \alpha / 2) ), & \quad \theta \leq -\q(\alpha / 2) \\
% & (\theta -\q(1 - (\alpha - \beta_-)), \theta + \q(1 - \beta_-)), &\quad  -\q(\alpha / 2) < \theta \leq 0 \\
% & (\theta - \q(1 - \alpha / 2), \theta + \q(1 - \alpha / 2)), &\quad 0 < \theta \\
% \end{aligned}
% \end{cases}
% \end{equation}
%where, $\beta_- \in (\alpha /2, \alpha]$ satisfies $ \q(1 - \beta_-) - \q(1 - (\alpha - \beta_-) )= r 2 \q(1 - \alpha / 2).$ The CI is obtained by inverting the acceptance region (\cref{eq:acceptance_amp}) and is given in section \ref{sect:marginal_ci_pratt}.
An example of the positive preferring acceptance regions, and the corresponding confidence intervals is depicted in Figure \ref{fig:explained_pp}. %This figure illustrates how the inflation of the acceptance region for $\theta \leq 0$ results in a lower acceptance region upper-bound. Furthermore, it shows how for $\theta > 0$ there is no inflation. These acceptance regions when inverted result in a CI with better sign determination for $Y> 0$ and length comparable with the $\Am$-shortest CI.


\begin{figure}
 \centering
  \centering
 % \textbf{Positive-Preferring Acceptance Regions and Resulting CIs with $\epsilon = 0.0126$}\par\medskip
 \includegraphics[width=0.7\textwidth,height=5cm]{../validation/generated/manuscript_assets/explained_ci.pdf}
 \caption{\small For a test statistic $Y\sim N(\theta,1)$,we illustrate positive-preferring acceptance regions and some resulting CIs at level $\alpha=0.4$ (chosen for readability).
 The parameter governing the preference is $\epsilon=0.0126$.  The acceptance region for $\theta=0$ ranges from $-2.23$ to $0.28$, extending towards negative values. %For $\theta < 0$, the lower bound decreases linearly until $\theta = -0.84$, where
 At $\theta = -0.84$ the acceptance region reverts to its shortest. The discontinuity at $\theta = 0$ causes the upper bound to jump from $0.28$ to $0.84$ when $\theta$ increases slightly.
 %The vertical dotted line indicates $Y$ values leading to a CI with a lower bound of 0, excluding 0. The vertical dashed line shows $Y$ ranges where the CI upper bound is 0, including 0.
 The blue horizontal lines represent CIs from inverted acceptance regions: dotted line for CI $(0, 1.19)$ around $y=0.35$, dashed line for CI $(-2.1, 0]$ around $y=-1.25$, and solid line for CI $(-1.19, 0.49)$ around $y=-0.35$. %Broader horizontal segments represent $\mathcal{A}^{-1}$, combined with thinner segment it forms the convex hull of broader segments.
 }\label{fig:explained_pp}
\end{figure}

For the normal model and $\theta>0$, the expected length is no larger on the validated parameter grid; the following normal-specific proposition records the corresponding analytic statement. The distribution-free version is not asserted.
 \begin{proposition}
  %Suppose the density of $Y$ is positive on the real line. Then
   If $Y\sim N(\theta,1)$ and $\theta>0$, the expected length of the direction-preferring convex-hull CI is at most that of the standard CI: $\mE_{\theta}(|\mathcal I_{\pp}(Y; \alpha)|)\leq \mE_{\theta}(|\mathcal I_{std}(Y; \alpha)|).$
 \end{proposition}
\begin{proof}
  For the true data generation with $\theta>0$, the upper bound of the acceptance region at $\tau\leq 0$ is lower for $\mathcal A_{\pp}$ than for ${\mathcal A_{\ns}}$. Therefore $\mP_{\theta}(Y\in \mathcal A_{\ns}(\tau))\geq \mP_{\theta}(Y\in \mathcal A_{\pp}(\tau))$ for $\tau\leq 0.$ For $\tau>0$, $\mathcal A_{\ns}(\tau) = \mathcal A_{\pp}(\tau).$ It thus follows that $\int_{\tau\neq \theta} \mP_{\theta}(Y\in \mathcal A_{\pp}(\tau))\leq \int_{\tau\neq \theta} \mP_{\theta}(Y\in \mathcal A_{\ns}(\tau)).$ The result follows from Pratt's identity \eqref{eq-pratt-identity}.
\end{proof}

%\subsubsection{The Choice of the Inflation Parameter} \label{sect:choose_r}

When applying the direction-preferring confidence intervals, the analyst must set the value of $\epsilon$. This parameter governs the trade-off between the power to determine the sign and the resulting length of the confidence interval. Specifically, the minimal value of $Y$ for which the sign is declared positive is $q_{1-\alpha+\epsilon}$. As $\epsilon$ decreases, sign determination becomes possible at lower values of $Y$, but at the cost of greater acceptance region inflation, and worse sign determination when $Y<0$. In \S~\ref{sect:choose_r}, we suggest a default value of $\epsilon$ that, compared with $\epsilon=0$,  achieves nearly the same probability of sign determination yet a much shorter CI when $Y<0$.

% This trade-off is illustrated in \cref{fig:epsilon_vs_r}. It appears, that the majority of the gain is obtained when the acceptance region is inflated by $1.25$, which corresponds to $\epsilon = 5.8 \cdot 10^-4$.\rh{I don't understand this last sentence. How about showing the acceptance region inflation versus the $0.95+\epsilon$ quantile?}

% \begin{figure}
% \centering
% \includegraphics[width=1\textwidth,height=9cm]{images/epsilon_vs_r.pdf}
% \caption{Trade-off between $\epsilon$ and acceptance region inflation. Smaller values of $\epsilon$ allow sign determination for lower observed values $Y$, but result in longer confidence intervals.\rh{Maybe say that the acceptance region inflation is the same as the largest inflation in the CI? Add a panel of Acceptance region inflation versus $q_{0.95+\epsilon}$? Need to mention in caption that $\alpha = 0.05$ and $Y\sim N(\theta, 1)$, right? }}\label{fig:epsilon_vs_r}
% \end{figure}






\subsubsection{Direction-preferring Versus Asymmetric Equivariant CIs} \label{sect:comp_equivariant}

When interest lies mainly in interval estimation in one direction, a simpler approach is to construct CIs where the confidence level differs between the lower and upper bounds. Although the positive sign determination may be the same using both approaches, the simpler approach tends to produce much wider CIs, and does not coincide with the standard CIs for any realized test statistic. In this subsection, we  demonstrate this argument.

The acceptance region using this simpler approach, for positive preference, is $$\mathcal{A}_{eq}(\theta; \alpha, \epsilon) = \left( \theta - q_{1-\epsilon},\; \theta + q_{1-\alpha+\epsilon} \right).$$
where $\epsilon \in (0, \alpha / 2]$ controls the preference to the positive direction over the negative. %Similar to the $\epsilon$ in the non-equivariant CIs.
The resulting CI is $$ \mathcal{I}_{eq}(Y;\alpha, \epsilon) = (Y - q_{1-\alpha+\epsilon}, Y - q_{1- \epsilon}).$$

\begin{figure}
 \centering
 %  \textbf{Comparison of PP, $\Am$-shortest, and Equivariant CIs}\par\medskip
\includegraphics[width=0.6\paperwidth, height=9cm]{../validation/generated/manuscript_assets/equivariant_vs_non_equivariant.pdf}
 \caption{Comparison of the upper and lower bounds for each realized $Y$ for direction-preferring and asymmetric equivariant 95\% CIs, using the generated marginal tail allocation $\epsilon=\DefaultMarginalEpsilon$ at $r=\DefaultInflation$. Standard 95\% CIs are also shown.}
 \label{fig:comparing_equi}
\end{figure}

% To make a fair comparison between the equivariant CI and the positive-direction preferring CI, we set $\epsilon=2.8 \cdot 10^-4$ for both CIs. The positive sign-determination probability is the same for both CIs, and the acceptance region for both when $\theta = 0$ is $1.3$ times the acceptance region of the shortest acceptance-region.

Figure \ref{fig:comparing_equi} provides the three CIs considered $\mathcal I_{std}(Y; \alpha), \mathcal I_{\pp}(Y; \alpha, \epsilon),$ and $\mathcal I_{eq}(Y;\alpha, \epsilon)$. The parameter $\epsilon$ is the same for both the positive preferring and asymmetric equivariant methods, so they determine the positive sign for the same realized value $Y$, and their acceptance region is the same at the boundary null value $\theta=0$. The direction-preferring CIs have the following advantages over the asymmetric equivariant ones: they tend to be much shorter;
their negative sign determination is considerably better
(specifically, for $Y\sim N(\theta,1)$, the upper bound of the 95\% CI is non-positive for $Y < -1.96$ with the direction-preferring method, and for $Y<-3.45$ for the asymmetric equivariant method). The only advantage of the asymmetric equivariant CI is a higher lower-bound for $ Y > 0$, but this comes at a cost of a much longer CI ($5.08$ vs $3.91$).

% , this comparison highlights several benefits of the PP CI over its equivariant counterpart. Specifically, the PP , excludes positive signs for $Y < -1.96$ compared to $Y<-3.45$ for the Equivariant (1.3) CI, while both CIs determine positive signs for $Y > 1.65$. The advantage of the Equivariant (1.3) CI is a higher lower-bound for $ Y > 0$, but this comes at a cost of a much longer CI ($5.08$ vs $3.91$).


\subsection{The Analysis of Secondary Outcomes in \cite{Manson2019MarineN3VITAL}}\label{subsec-Manson-marginal}


 Direction-preferring CIs are particularly suitable for secondary outcomes in clinical trials. In the study of \cite{Manson2019MarineN3VITAL} introduced in \S~\ref{subsec:intro-motivation},  when fish oil consumption is indeed beneficial, it is important to quantify the magnitude of the reduction in risk. If it is not beneficial, however, the precise quantification is less important.

 For the 22 secondary endpoints in \cite{Manson2019MarineN3VITAL}, five standard $95\%$ CIs exclude the no-effect value, corresponding to two-sided $p$-values at most 0.05.  The test statistic is the estimated risk without versus with the fish-oil supplemen, expressed  on the log scale, so the no-effect value is zero on the log scale (or one on the original scale).
 Figure \ref{fig:manson} shows CIs corrected for selection of these five outcomes to guarantee FCR control, along with the uncorrected marginal method (which has no coverage guarantee) and the simultaneous Bonferroni correction method (which may be overly conservative, at it guards against the event that at least one of the 22 constructed CIs fails to cover its parameter value).


 Applying the BY05 procedure of \cite{benjamini2005false} on the five selected outcomes of interest using standard CIs, only one outcome (total myocardial infarction, CI on the logo scale [0.056, 0.601], on the original scale [1.06,1.824] ) is entirely above the no-effect value. However, using the direction-preferring CIs, four outcomes are entirely above the no-effect value: total myocardial infarction (CI on the log scale [0.056, 0.601], on the original scale [1.06,1.824]); total myocardial infarction excluding the first 2 years of follow-up (CI on the log scale (0, 0.668], on the original scale (1,1.950]);
 total coronary heart disease (CI on the log scale (0,0.601], on the original scale (1,1.671]); and PCI (CI on the log scale (0,0.388], on the original scale (1,1.474]).
 %Direction-preferring CIs are superior to standard two-sided CIs in this context: when the estimated effect is above the null value, the standard CIs are at least as long as the direction-preferring CIs, and their bound near the null is less informative. Although PP CIs may be longer than standard two-sided CIs when the estimated effect lies below the null value, both methods lead to the same conclusion of no benefit. Thus, this limitation has little practical consequence.
 % This example shows that by constructing direction-preferring CIs and choosing multiplicity adjustments carefully, meaningful sign determination can be retained: .



 Applying the Bonferroni correction, all resulting confidence intervals (CIs)  become much wider and cover the null value in Figure \ref{fig:manson}. The loss of sign determination with the simultaneous correction for multiplicity is one of the reasons cited by \cite{harrington2019new} against correcting for multiplicity. We argue that for this application,  it is enough to control the FCR at level  0.05 level on the selected outcomes of interest, where the selected are the outcomes with nominal 95\% CIs that do not cover the null value (i.e., those with two-sided $p$-values at most 0.05). With FCR rather than simultaneous control, some sign determination is still possible. The direction-preferring intervals strengthen this: the standard two-sided intervals indicate benefit for one outcome, while the direction-preferring intervals indicate benefit for four of the five outcomes.

\begin{figure}
 \centering
 \centering
 \includegraphics[width=1\textwidth,height=9cm]{../validation/generated/manuscript_assets/manson_by_adjusted.pdf}
 \caption{For the 22 secondary endpoints in \cite{Manson2019MarineN3VITAL} and $\alpha=0.05$: the point estimate (red square) along with the standard $1-\alpha$ level CIs (red points); the Bonferroni adjusted standard $1-\alpha/22$ level CIs (gray dash dotted lines); the BY05 adjusted standard $1-5\alpha/22$ level CIs on the five selected outcomes (solid blue); the BY05 adjusted direction-preferring $1-5\alpha/22$ level CIs on the five selected outcomes (solid cyan). }. \label{fig:manson}
\end{figure}





%\section{Numerical examples}
%\subsection{A simulation comparing the standard, MP, and PP CIs }





\section{Generalized CIs in the Conditional Setting}\label{sec-conditional}
We consider the setting in \cite{weinstein2013selection}, where constructing a CI for $\theta$ is of interested only if  $|Y|$ exceeds a threshold $c$.  Given the selection event $|Y|\geq c$, a {$1-\alpha$ \it conditional CI} satisfies
\begin{equation} \label{eq:cond_ci_general}
    \mathbb{P} ( \theta \in \Ic(Y) | |Y| > c ) \geq 1 - \alpha.
\end{equation}
%Constructing conditional CIs is useful following selection. The idea is to build intervals that control coverage given that the parameter was ‘interesting enough’ to surpass some selection threshold. A common selection rule is that the absolute value of the estimator, $|Y|$, is above a certain threshold.
%In many cases, the threshold is the one needed for rejecting the null hypothesis, see example in \S~\ref{subsec-Manson-conditional}.
If a parameter is of interest only if it is  rejected at significance level of $0.05$, the  CI construction follows only if $|Y| \geq q_{0.975}$ for a normal test statistic $Y\sim N(\theta,1)$. This is the case in the secondary outcomes example in \S~\ref{subsec-Manson-marginal} which we revisit in  \S~\ref{subsec-Manson-conditional}.

Since the selection event $\{y:  |y|>c\}$ restricts the possible values of $Y$, the distribution is truncated to the region $(-\infty, -c]\cup [c,\infty)$. As a result, the usual unconditional coverage of the marginal confidence interval no longer applies. Instead, we use for CI construction   the conditional distribution of $Y$ given that $|Y|>c $ by $[Y||Y| > c]$. We denote by  $F^c_\theta$, $f^c_\theta$, and $q^c_\theta$  the cumulative distribution, density, and quantile function of $[Y||Y| > c]$. To ease notation, we denote $q^c_p$ as $q^c_0(p)$. %$F^c_0(p)^{-1}$.
%The conditional distribution is truncated at the selection threshold and the density is scaled according to the total truncation probability.

\subsection{Review of conditional CIs}\label{subsec-review-conditional}
For each of the confidence intervals discussed in the marginal setting (i.e., standard and MP), there is the respective conditional CI which is constructed by replacing $f_\theta(y)$ with $f^{c}_\theta$ when obtaining the acceptance region.

The conditional standard CI is obtained by inverting the standard acceptance region   $\Ac_{\ns}(\theta) = \{y: f_\theta^c(y) \geq \xi\}$, where $\xi$ is such that $\mathbb{P} \left( Y \in \Ac_{\ns}(\theta) \right) = 1 - \alpha$. The only  difference from the marginal construction is that $f_\theta(y)$ is replaced with $f^{c}_\theta(y)$ when defining the acceptance region. Similarly, the MP CI discussed in \S~\ref{subsec-review-marginal} also admit a conditional version detailed in Appendix \ref{sect:description_full}. The resulting conditional CIs are illustrated in Figure \ref{fig:all_ci_ar}, along with the novel conditional direction-preferring CIs we describe in \S~\ref{subsec-conditional-PP}.
% For each of the confidence intervals discussed in the marginal setting (i.e., standard and MP), there is the respective conditional CI which is constructed by replacing $f_\theta(y)$ with $f^{c}_\theta$ when obtaining the acceptance region.
% For example, the standard acceptance region is obtained by finding $\Ac_{\ns}(\theta) = \{y: f_\theta^c(y) \geq \xi\}$, where $\xi$ is such that $\mathbb{P} \left( Y \in \Ac_{\ns}(\theta) \right) = 1 - \alpha$. See Figure \ref{fig:all_ci_ar} for a visual representation and appendix \ref{sect:description_full} for a detailed description.


\cite{weinstein2013selection} introduced  a third variant, the conditional quasi-conventional CI,  which offers a better balance between early sign determination and length.   Like the conditional CIs discussed above, this variant   treats both directions of inference symmetrically. Since its performance on sign determination and length is in between the other two, we omit it from further comparison for simplicity.  In \S~\ref{sec-single-comparison} we show that the proposed conditional direction-preferring CIs achieve, in the preferred direction for all $\theta>0$, the same sign determination probability as with the conditional MP CI and a better length than the conditional standard CIs.





\subsection{Direction preferring conditional CI}\label{subsec-conditional-PP}

The authoritative conditional confidence set is defined by acceptance-region inversion,
\[
\mathcal C^c_{\pp}(y;r,c,\alpha)=\{\theta:y\in\mathcal A^c_{\pp}(\theta;r,c,\alpha)\}.
\]
This set has exact conditional coverage by construction. The user-facing two-bound interval is $[\inf\mathcal C^c_{\pp},\sup\mathcal C^c_{\pp}]$, with endpoint closure retained separately; it is a conservative convex hull whenever the exact set is disconnected. The full piecewise form in the supplement is retained only as a generated, numerically checked description of this hull.
% Suppose an analyst is interested in constructing positive-preferring CIs for a selected parameter $\theta$, the parameter selection occurs based on the criterion $|Y| > c$, where $c$ is some predefined threshold. For example, if $Y\sim N(\theta,1)$, a typical threshold would be $c=1.96$.
As in the marginal setting in \S~\ref{sect:direction_ci}, the direction preference CI depends on an inflation parameter $\epsilon$ when $\theta\leq 0$. This parameter  determines the lower and upper bounds of the acceptance region at $\theta = 0$. It thus determines at $\theta=0$  the ratio of the length between the direction-preferring acceptance region $\mathcal A^c_{\pp}(0; \epsilon, c, \alpha)$ and the shortest acceptance region : $$r: = \frac{|\mathcal A^c_{\pp}(0; \epsilon, c, \alpha)|}{ |\mathcal A^c_{std}(0,\alpha)|}.$$

For best positive-sign determination, we  require that when $\theta \leq 0$, the acceptance region has an upper bound no greater than the one at $\theta=0.$ This is satisfied by defining the lower bounds and upper bounds of the acceptance region, $l_1(\theta; r)$ and $ u_1(\theta; r)$, as the solutions to the following two equations:  \begin{enumerate}
 \item \textbf{Length}: The length of the acceptance region, defined as the length of the standard acceptance region excluding the truncated portion, is: $u_1(\theta) - l_1(\theta) - 2c = r |\Ac_{\ns}(\theta; \alpha)|$.
 \item \textbf{Coverage probability}: The probability that $Y$ falls within the acceptance region is $1 - \alpha$, i.e.,  $\Fc(l_1(\theta)) + 1 - \Fc(u_1(\theta)) = \alpha$.
\end{enumerate}
%After obtaining $r$ it is held constant across $\theta$. In the marginal setting, this is not an issue as the length of the shortest (standard) acceptance region is constant.
%A different approach was to hold the probability at each end constant, however, this yield a worse performance for the sign determination in the non-preferred direction.

We can improve the length in the non-preferred direction by reverting back to the standard acceptance region when $\theta$ is small enough.
The direction-preferring acceptance region (in the positive direction), $\Ac_{\pp}(\theta; \epsilon, c, \alpha)$, is therefore as follows for $\epsilon \in (0, \alpha/2)$:  \begin{equation} \label{eq:spcmp_acceptance}
\Ac_{\pp}(\theta; \epsilon, c, \alpha)=
\begin{cases}
\begin{aligned}
& \Ac_{\ns}(\theta; \alpha) &\quad \theta > 0 \\
& \left( l_1(\theta; r), u_1(\theta; r) \right) \setminus [-c,c] & \quad \theta^-_1 < \theta \leq 0 \\
& \Ac_{\ns}(\theta; \alpha) & \quad \theta \leq \theta^-_1 \\
\end{aligned}.
\end{cases}
\end{equation} where  $r = \frac{ q^c_{1 - \alpha + \epsilon} - q^c_{\epsilon} - 2c}{|\Ac_{\ns}(0; \alpha)|}$, and $\theta^-_1$ denotes the value of $\theta$ for which the upper bound of the acceptance region of length $r|\Ac_{\mathrm{\ns}}(\theta; \alpha)|$ is $-c$. Thus, $\theta^-_1$ is the solution to $$ F^c_{\theta^-_1}(-c - r |\Ac_{\mathrm{\ns}}(\theta; \alpha)|) + \left(1 - F^c_{\theta^-_1}(-c) \right) = \alpha.$$


By inverting the acceptance region, we obtain the conditional direction-preferring CI; for brevity, its   details are deferred to \cref{sect:pp_ci} .%



% The acceptance region for $ \theta_1^{-} < \theta \leq 0$ must satisfy two constraints: \begin{enumerate}
%  \item \textbf{Length}: The length of the acceptance region must be $r \cdot |\mathcal{A}_{\ns}(\theta; \alpha)|$.
%  \item \textbf{Coverage probability}: The probability that $Y$ falls within the acceptance region must be equal to $1 - \alpha$.
% \end{enumerate} There are two acceptance regions that comply to these conditions, one extends in the positive direction (compared to the standard acceptance region), and the other towards the negative values. We define $l_1(\theta; r), u_1(\theta; r)$ as the lower and upper bound of the acceptance region extending towards the negative values of $Y$. As the acceptance region has a lower upper-bound the probability of sign-determination for $\theta > 0$ increases.
% They can be obtained by solving
% $$\Fc(l_1(\theta)) + 1 - \Fc(u_1(\theta)) = \alpha \quad \text{and} \quad u_1(\theta) - l_1(\theta) - 2c = r |\Ac_{\ns}(\theta; \alpha)|, $$ where $|\mathcal{A}_{\ns}(\theta; \alpha)|$ is the length of the standard acceptance region (excluding the truncated region). The respective CI is given in \cref{sect:pp_ci}.%


\subsection{Revisiting the analysis of secondary outcomes in \cite{Manson2019MarineN3VITAL}}\label{subsec-Manson-conditional}

In \S~\ref{subsec-Manson-marginal} we presented the benefit of using marginal direction-preferring CIs for the 22 secondary outcomes. Since all 22 outcomes were defined in advance, they constitute a family of parameters on which we can apply the BY05  procedure for FCR control. For comparison, for the five selected outcomes with marignal $95\%$ CIs that exclude the null-effect value (i.e., with two-sided $p$-value at most 0.05), we constructed the direction-preferring conditional CIs in order to compare them to the non-conditional ones.

Figure \ref{fig:manson2} shows the resulting CIs. All ot the direction-preferring conditional 95\% CIs include the null-effect value, and  they are considerably longer than the direction-preferring marginal CIs corrected for multiplicity by the BY05 procedure (which allows positive sign determination for four of the five outcomes). As we  show in \S~\ref{sect:selected_paramters} that this is indeed expected.

The conditional guarantee is appealing since it is valid regardless of the number of outcomes examined. It also provides a stronger guarantee than FCR control on the family of secondary outcomes, since conditional control implies FCR control \citep{weinstein2013selection}. However, this stronger guarantee comes at the cost  wider intervals than with the BY05 procedure. Therefore, we recommend using conditional CIs only when the BY05 procedure is not appropriate. This is the case, e.g., when outcomes that were not part of the  prespecified family of secondary outcomes.



\begin{figure}
 \centering
 \centering
 \includegraphics[height=7cm]{../validation/generated/manuscript_assets/manson_fcr_and_conditional.pdf}
 \caption{For the 22 secondary endpoints in \cite{Manson2019MarineN3VITAL} and $\alpha=0.05$: the point estimate (red square) along with the standard $1-\alpha$ level CIs (red points); the BY05 adjusted direction-preferring $1-5\alpha/22$ level CIs on the five selected outcomes (solid cyan); the direction-preferring $1-\alpha$ level conditional CIs on the five selected outcomes (solid black) for the selection rule that the two-sided $p$-value for the no-effect null hypothesis is at most $0.05$. } \label{fig:manson2}
\end{figure}






\section{Comparison of direction preferring (marginal and conditional) CIs to standard and MP alternatives
%ARs and CIs across marginal and conditional settings
}\label{sec-single-comparison}

The qualitative comparison of the direction preferring CIs to the standard and MP CIs is similar in the marginal and conditional setting. Therefore, we display it side by side. We start by suggesting a default value for the inflation parameter $\epsilon$ in \S~\ref{sect:choose_r}. Then we compare the shape of the constructed CIs in the $Y$ versus $\theta$ plane in \S~\ref{subsec-single-comparison}, and assess the power to determine the sign and expected length for a range of parameter values in \S~\ref{sect:simulation}.  For brevity, we refer to the positive direction-preferring CI as the $\pp$ CI.


\subsection{The Choice of the Inflation Parameter} \label{sect:choose_r}

For a given confidence level $1 - \alpha$, the only free parameter when constructing the direction-preferring CIs is the inflation parameter $\epsilon$. It controls the trade-off between the minimal observed value of $Y$ for which the sign is determined and the length of the CI for the negative values. Since the analyst is interested mainly in positive effect size estimates, we examine the gain, in terms of the minimal value of $Y$ for which the sign of $\theta$ is determined from decreasing $\epsilon$ from $\alpha/2$ to zero. Rather than assessing the gain for a change in $\epsilon$, we look at $r$ the ratio of the acceptance region length at $\theta=0$ relative to the standard acceptance region.
This decision has no effect in the marginal setting: fixing $r$ for all $\theta<0$ is the same as fixing $\epsilon$, since the length of the acceptance region is constant when $-q_{1-\alpha/2} < \theta \le 0$.
When $\epsilon$ is fixed, the resulting acceptance regions can be substantially larger than the shortest acceptance region (more than the equivalent $r$ inflation occurring at $\theta = 0$). This leads to longer acceptance regions overall, with only a minor gain in the form of a slightly reduced upper bound in a narrow parameter range where the  acceptance region contains $0$. Consequently, this reduction provides little practical benefit. For this reason, we prefer to fix $r$ and use the dp$+$ construction (see Figure~\ref{fig:diff_ar}).


\begin{figure}
 \centering
  % \textbf{Comparison of BY05-Adjusted and Conditional CIs }\par\medskip
\includegraphics[width=0.4\paperwidth]{../validation/generated/manuscript_assets/diff_comparison_dp_vs_quantile.pdf}
 \caption{Difference between acceptance-region bounds obtained by fixing $r$ versus fixing $\epsilon$. The curves show the bound differences over $\theta$. The values $r=\DefaultInflation$ and $\epsilon=\DefaultMarginalEpsilon$ are generated to be equivalent at $\theta=0$.}
 \label{fig:diff_ar}
\end{figure}



We examine the value in the marginal and conditional settings for a normally distributed estimator, $Y \sim N(\theta, 1)$. In the conditional setting the truncation values is set to $c = q_{0.025} = 1.96$, this correspond to a common selection threshold used for secondary end-points in clinical trials.

Figure \ref{fig:choosing} shows that the gain from inflation diminishes rapidly beyond $r=\DefaultInflation$. The authoritative conversions give $\epsilon=\DefaultMarginalEpsilon$ in the marginal setting and $\epsilon=\DefaultConditionalEpsilon$ in the conditional setting at $\alpha=\DefaultAlpha$ and $c=\DefaultCt$. The values are generated by the package mapping helpers rather than entered manually.

Note that a default value of $r=1.3$ for unit variance is equivalent to a default value of $1.3\sigma$ for $Y\sim N(\theta,\sigma^2)$.

 %%% Add the acceptance regions as panel A and panel B will be the CI
\begin{figure}
 \centering
 \includegraphics[width=0.5\textwidth]{../validation/generated/manuscript_assets/determining_r_l.pdf}
 \caption{The minimal $y$ for sign determination by the \pp CI as a function of $r$. Here $\alpha=\DefaultAlpha$, $c=\DefaultCt$, and the vertical line is $r=\DefaultInflation$, corresponding to $\epsilon=\DefaultMarginalEpsilon$ marginally and $\epsilon=\DefaultConditionalEpsilon$ conditionally.}
 \label{fig:choosing}
\end{figure}






\subsection{An illustration of the three CI construction methods}\label{subsec-single-comparison}
A comparison of the confidence intervals and acceptance regions in the marginal and conditional settings is shown in Figure \ref{fig:all_ci_ar}, where $Y \sim N(\theta, 1)$.  The \pp CI can determine that $\theta > 0$ for much lower realizations of the test statistic than the other two methods. Specifically, the  CI is entirely above zero when $Y$ is greater than:  1.65 (marginal setting) and 2.81 (conditional setting) for $\pp$ CI; 1.96 (marginal setting) and 3.02 (conditional setting) for the standard  and MP CIs. Moreover,  the \pp CI determines that $\theta \leq 0$ for the same observed values as the standard CI (although the standard CI can assert that $\theta < 0$), i.e., when  $Y$ is smaller than:  -1.96 (marginal setting) and -3.02 (conditional setting). The smallest Y above which the CI lower bound is $>0$ is also the same for the \pp and standard CIs, and it is much higher (i.e., less informative) for the MP CI. Specifically, the lower bound is $>0$ when $Y$ is greater than: 1.96 (marginal setting) and 3.02 (conditional setting) for  \pp and standard CIs; 3.45 (marginal setting) and 3.87 (conditional setting) for the MP CI.
Finally, the largest Y below which the CI upper bound is $<0$ is the same for the \pp and MP CIs, and it is much higher (i.e., more informative) for the standard CI. Specifically, the upper bound is $<0$ when $Y$ is less than: -3.45 (marginal setting) and 3.87 (conditional setting) for  \pp and MP CIs; -1.96 (marginal setting) and -3.02 (conditional setting) for the MP CI.



\begin{remark}\label{rem-lengthMP}
The MP CIs can have a shorter length compared to the standard CI when $Y$ is close to $0$.
For small $|Y|$, the CI length is determined by the upper bound of an acceptance region obtained for $\theta < 0$, and by the lower bound of an acceptance region for $\theta > 0$ (see Figure \ref{fig:all_ci_ar}).
As both acceptance region bounds are closer to $0$ compared to those of the shortest (standard) acceptance region, after the inversion, the resulting CI is shorter than the standard CI.
This happens only when zero is included in the CI, so this does not aid in the determination of the direction of the effect. As $|Y|$ grows larger, and the CI results in the inversion of acceptance regions of a sole sign, the MP CI becomes longer than the standard CI.
\end{remark}





\begin{figure}
 \centering
 % \textbf{Comparing Acceptance Regions and CIs for \pp, MP, and standard Methods}\par\medskip
 \includegraphics[width=1\textwidth]{../validation/generated/manuscript_assets/ar_ci_all.pdf}
 \caption{Comparison of the acceptance regions and confidence intervals of the \pp\ with the MP and standard methods at $r=\DefaultInflation$. For the conditional method, $c=\DefaultCt$ and $\alpha=\DefaultAlpha$. The generated tail allocations are $\DefaultMarginalEpsilon$ and $\DefaultConditionalEpsilon$. Throughout, $Y \sim N(\theta,1)$. %\rh{How about putting in the caption the discontinuity points in the upper bound curve and lower bound curve of \pp and MP (ignoring the zero or truncated area)? }
 }
 \label{fig:all_ci_ar}
\end{figure}


% \begin{table}[]
% \centering
% \begin{tabular}{c|ccc||ccc|}
%             & \multicolumn{3}{c||}{Marginal} & \multicolumn{3}{c|}{Conditional} \\
%             \hline
%             & standard & MP  & \pp  & standard  & MP  & \pp  \\
%             \hline

%  $Y$ above which & & & & & &\\
% CI Lower Bound $> 0$       & 1.96   & 3.45 & 1.96 & 3.02    & 3.87 & 3.02 \\
%  Smallest $Y$ for which & & & & & &\\
%  Determine $\theta > 0$    & 1.96   & 1.96 & 1.65  & 3.02    & 3.02 & 2.81 \\
%  Largest $Y$ for which & & & & & &\\
%  Determine $\theta \leq 0$   & -1.96  & -1.65 & -1.96 & -3.02    & -2.81 & -3.02 \\
% %$\theta \geq 0$   & 1.96   & 1.65 & 1.65  & 3.02    & 2.81 & 2.81 \\
%  $Y$ below which & & & & & &\\
%  CI Upper Bound $< 0$      & -1.96  & -3.45 & -3.45 & -3.02    & -3.87 & -3.87 \\
% % $\theta < 0$    & -1.96  & -1.96 & -3.45 & -3.02    & -3.02 & -3.87 \\
% \end{tabular}
% \caption{Comparison of critical values
% for three CIs methods—standard, MP, and \pp under both marginal and conditional settings. The table shows the values of $Y$ closest to 0 for which the CI upper bound is less than 0, $\theta \leq 0$ is determined, $\theta > 0$ is determined, and the CI lower bound is greater than 0.}
% \label{tab:crit_vals}
% \end{table}


\subsection{Simulations comparing \pp with MP and standard CIs} \label{sect:simulation}

By construction, the direction-preferring CIs will have better sign determination for the preferred sign compared to the standard and MP CIs. The goal of the simulation is to quantify the increase in sign determination, as well as the length and the minimal effect estimate.
We adopt Tukey's point of view, in which $\theta \neq 0$. This implies we are interested in sign-determination with or without the exclusion of 0.
The test statistic $Y$ is sampled from $N(\theta_i, 1)$ where $\theta_i \in \{-4, -3.95, \ldots, 4\}$. In the conditional setting samples are drawn from the truncated normal distribution $[Y| |Y| > 1.96]$.



Three metrics are compared: the average length of the CI; the average minimal effect estimate (for $y > 0$ it is the average of the CI lower bound, and for $y < 0$ it is the average of the CI upper bound); and the probability of sign determination from the CIs (i.e., the probability that the interval includes only one sign).

%%% Add the acceptance regions as panel A and panel B will be the CI
\begin{figure}
 \centering
  \includegraphics[width=0.9\paperwidth]{../validation/generated/manuscript_assets/simulation_summary_result.pdf}
 \caption{Comparing the methods over $\theta$ at 95\% confidence and $r=\DefaultInflation$. The generated marginal and conditional allocations are $\DefaultMarginalEpsilon$ and $\DefaultConditionalEpsilon$. Results are based on 100 data generations per $\theta$.}
 \label{fig:sim_summary}
\end{figure}

Figure \ref{fig:sim_summary} shows the results. The qualitative conclusions for both conditional and marginal settings are similar. As expected, the \pp CIs have for $\theta >0$ : a better  sign determination probability compared to the standard CI;
the same sign determination probability as the MP CIs, but with a much higher (more informative) lower bound (minimal effect estimate) on average. On the other hand, for $\theta < 0$, the \pp CIs have: a higher (less informative) average minimal effect estimate than the standard CIs, with the same sign determination probability; worse sign determination than the MP CIs, with slightly less informative minimal effect estimation on average.

Since the \pp acceptance regions revert to the standard possible ones for sufficiently large $\theta$, for large estimator values, the \pp CIs are identical to the standard CIs. This means that on average, for large values of $|Y|$ the \pp CIs are shorter than the MP CIs. For smaller values of $|Y|$ the MP CI is shorter than the standard CI (see Remark \ref{rem-lengthMP} for an explanation).




\section{Comparing BY05-Adjusted and Conditional CIs} \label{sect:selected_paramters}


%In many modern scientific endeavours some selection of the interesting parameters takes place \citep{benjamini2020selective}. When ignoring the selection the inference is biased and the marginal coverage guarantees of the CIs no longer hold (need reference?). Let $\boldsymbol{Y}$ denote the vector of $m$ estimators of parameter vector $\boldsymbol{\theta}$, furthermore, assume $Y_i \sim N(\theta_i, 1)$. CIs are constructed for the parameters selected according to the selection rule $S(.)$, which is a mapping from $\mathcal{R}^m$ to the power set of $\{1, \ldots, m \}$. The set $S(\boldsymbol{Y})$ consists of the indices of the selected parameters. For each selected parameter $\theta_j, j \in S(\boldsymbol{Y}),$ a CI $\mathcal{I}(Y_j; \alpha)$ is constructed. Denote by $\mathrm{V}$ the number of selected non-covering CIs $\mathrm{V} = | \{j : \theta_j \notin \mathcal{I}(Y_j), j \in S(\boldsymbol{Y})\}| $.

%There are a few different types of false coverage error rates that the CIs can control after selection. First, simultaneous non-coverage, $ \mathbb{P} ( \mathrm{V} \geq 1) $. The Bonferroni adjustment, using a confidence level of $1 - \frac{\alpha}{m}$ for each parameter is the simplest adjustment. It assures that $\mathbb{E} ( \mathrm{V}) \leq \alpha,$ and therefor provides simultaneous coverage at level $1 - \alpha$.


%Second, the false coverage rate (FCR), $$ \mathrm{FCR}: \mathbb{E} \left[ \frac{V}{\max(|S(\boldsymbol{Y})|, 1)} \right]. $$FCR control was first by \cite{benjamini2005false}, who suggested adjusting the confidence level to $1 - \frac{|S(\boldsymbol{Y})|}{m} \alpha$ to control the FCR at level $\alpha$. The adjusted CIs will be henceforth referred to as BY05-adjusted CIs. The correction is proven to control the FCR at level $\alpha$ for independent estimators in general. It was also proven to control the FCR for a specific type of positive dependency and one-sided selection. Empirically, the FCR is controlled under a wide variety of selection rules and dependencies.

%Third, the conditional coverage \cite{weinstein2013selection}. $\mathcal{I}^c(Y;\alpha)$ controls the conditional coverage probability at level $1 - \alpha$ if \begin{equation} \label{eq:cond_ci_general}
% \mathcal{I}^c(Y;\alpha): \mathbb{P} \left( \theta_i \in \mathcal{I}^c(Y_i; \alpha) | i \in S(\boldsymbol{Y}) \right) \geq 1 - \alpha.
%\end{equation}

% Conditional coverage control entails FCR control for independent test statistics \citep{weinstein2013selection}. The conditional control applies to each specific parameter individually, whereas the control of FWER or FCR is based on average expectation across all parameters. So the conditional coverage is controlled regardless of the number of parameters $m$, as long as the selection rules is based on individual thresholding, i.e., selection rules such as $|Y_i| > t_i$.
% This is especially important for exploratory mode of analysis where
% the family of parameters is not clearly defined (but the selection rule is). This
% is the case for exploratory endpoints in medical research, which are rarely adjusted for selection. In contrast BY05-adjusted CIs have meaningful FCR guarantee only among the family of $m$ parameters initially considered.

% Fourth, controlling the marginal FCR (mFCR), defined as,

% \begin{equation} \label{eq:mfcr}
% \mathrm{mFCR}: \frac{\mathbb{E} (V)}{\mathbb{E}(|S(\boldsymbol{Y})|)}.
% \end{equation}





%\subsection{Comparing BY05-Adjusted and Conditional CIs}

Conditional coverage control entails FCR control for independent test statistics \citep{weinstein2013selection}. The conditional control applies to each specific parameter individually, whereas the control of FWER or FCR is based on average expectation across all parameters. So the conditional coverage is controlled regardless of the number of parameters $m$, as long as the selection rules is based on individual thresholding, i.e., selection rules such as $|Y_i| > t_i$. This invites a comparison with the CIs designed to control the FCR, such as the BY05- adjusted CIs.



 For selected confidence intervals, we cannot prove FCR control for general dependence across the estimators, but  the conditional CIs control a closely related error, the marginal FCR,  over the selected parameters.
The result is formalized in the following proposition.
%Controlling the mFDR is very similar to controlling the FDR, unless the signal is weak or sparse \citep{sun2007oracle}. However, it is typically easier to prove mFDR control over FDR control.


\begin{proposition} \label{prop:mfcr}
    Assume that for any selected parameter, $\forall i \in S(\boldsymbol{Y})$, the conditional CI can be constructed at level $\alpha$ to satisfy \cref{eq:cond_ci_general}. Assume also that the probability of selecting at least one parameter is positive, i.e.,  $\{i: \mathbb{P}(i \in S(\boldsymbol{Y})) > 0\} \neq \emptyset.$ Then
    \begin{equation} \label{eq:mfcr}
\mathrm{mFCR}: =  \frac{\mathbb{E}  \left( \sum_{i=1}^m\mI(\theta_i \notin \mathcal{I}^c(Y_i), i \in S(\boldsymbol{Y})) \right) }{{ \mathbb{E} \left(\sum_{i=1}^m\mI(i \in S(\boldsymbol{Y})) \right) } }\leq \alpha.
\end{equation}
\end{proposition}
%  If $\forall i \in S(\boldsymbol{Y}), \exists \; \mathcal{I}^c(Y_i;\alpha )$ as defined in \cref{eq:cond_ci_general} and $\exists i: \mathbb{P}(i \in S(\boldsymbol{Y})) > 0$ then the confidence intervals control the mFCR (\cref{eq:mfcr}) at level $\alpha$.


\begin{proof}
  The denominator of the mFCR is positive, since  $\mathbb{E} \left(\sum_{i=1}^m\mI(i \in S(\boldsymbol{Y})) \right)\geq \mP(i^* \in S(\boldsymbol{Y}))>0$ for $i^*\in \{i: \mathbb{P}(i \in S(\boldsymbol{Y})) > 0\}$. Therefore,
  \begin{eqnarray}
		&& \mathrm{mFCR}  = \frac{\sum_{i=1}^m \mathbb{E}  \left( I(\theta_i \notin \mathcal{I}^c(Y_i), i \in S(\boldsymbol{Y})) \right) }{{\sum_{i=1}^m \mathbb{E} \left(I(i \in S(\boldsymbol{Y})) \right) } } =
		 \frac{\sum_{i=1}^m \mathbb{P} (i \in S(\boldsymbol{Y})) \mathbb{P} (\theta_i \notin\mathcal{I}^c(Y_i) |i \in S(\boldsymbol{Y}))}{\sum_{i=1}^m \mathbb{P} (i \in S(\boldsymbol{Y})) } \nonumber \\ && \leq
		 \frac{\sum_{i=1}^m \mathbb{P} (i \in S(\boldsymbol{Y})) \alpha }{\sum_{i=1}^m \mathbb{P} (i \in S(\boldsymbol{Y})) }  = \alpha, \nonumber
	\end{eqnarray}
    where the inequality follows from  \cref{eq:cond_ci_general}.
\end{proof}


% BY05-adjusted CIs require knowledge of both the number of selected parameters and the total parameter count, whereas conditional CIs depend solely on the estimator and the selection criteria. This distinction has practical implications: constructing conditional CIs necessitates obtaining the conditional distribution, while any existing CIs can be modified to control the FCR by simply adjusting the coverage probability. As a result, the BY CI adjustment is applicable to both \pp and MP CIs suggested for the marginal setting. For example, the BY05-adjusted MP CI will simply be $\mathcal{I}_{mp}\left(y;r, \frac{k}{m} \alpha \right)$.


Constructing conditional CIs necessitates obtaining the conditional distribution, while any existing CIs can be modified to control the FCR by simply adjusting the coverage probability.
Once the confidence intervals are obtained, conditional CIs offer greater flexibility compared to BY CIs. Conditional CIs maintain control over both the FCR and the conditional coverage probability for any subset of selected parameters, provided that the subset is chosen without using the observed values of
$\boldsymbol{Y}$. In contrast, BY CIs are more restrictive: their control is limited to the specific set of selected parameters for which they were adjusted.

%For example, consider a scenario where multiple parameters are associated with different groups or categories, and the parameters of interest are initially selected based on hypothesis tests conducted at a significance level $\alpha$. If the CIs are adjusted using the BY procedure, further narrowing the selection to parameters relevant to a specific group or category would invalidate the FCR control, as this additional selection goes beyond the scope of the original adjustment. In contrast, with conditional CIs, the FCR control and conditional coverage probability remain valid because the further selection is based solely on the category of interest and not on the observed values of $\boldsymbol{Y}$.


\begin{figure}
 \centering
  % \textbf{Comparison of BY05-Adjusted and Conditional CIs }\par\medskip
\includegraphics[width=0.7\paperwidth]{../validation/generated/manuscript_assets/comparing_fcr_and_conditional.pdf}
 \caption{Comparing BY05-adjusted CIs at various selection fractions with conditional \pp and standard CIs. The model is normal, $c=\DefaultCt$, $\alpha=\DefaultAlpha$, and $r=\DefaultInflation$; the tail allocations are generated as $\DefaultMarginalEpsilon$ and $\DefaultConditionalEpsilon$.}
 \label{fig:comparing_fcr_and_conditional}
\end{figure}


Figure \ref{fig:comparing_fcr_and_conditional} compares the conditional standard and direction-preferring CIs with the BY05-adjusted standard CI, $\mathcal{I}_{\ns}(.; \frac{|S(\boldsymbol{Y})|}{m} \alpha )$. This comparison includes BY05-adjusted CIs for various proportions of selected parameters $\frac{|S(\boldsymbol{Y})|}{m} \in $ ($5\%, 10\%, 25\%, 50\%, 100\%$) and juxtaposes them with the direction-preferring and the standard conditional CIs, both using a selection threshold of $c=1.96$. The estimator, $Y$, is sampled from $N(\theta, 1)$ and all CIs are constructed at $0.95$ confidence level.

Our analysis reveals that the standard conditional CI performs comparably to the BY05-adjusted CIs for sign determination when only 5\% of parameters are selected. The conditional direction-preferring CI aligns closely with the BY05-adjusted CIs in terms of sign determination for positive estimators at a 10\% selection rate and for negative estimators at a 5\% rate.

Additionally, we observe that the bounds farthest from zero are consistently closer to zero for conditional CIs compared to BY CIs. The bound closest to zero is comparable between the standard conditional CI and the BY05-adjusted CI with 5\% parameters selected for small $|Y|$. For $Y < 0$, when $Y$ is relatively large, the conditional direction-preferring upper-bound is relatively large. However, as $|Y|$ increase, the conditional CIs converge towards the standard marginal CIs without adjustment. The BY05-adjusted CIs are of fixed length as function of $Y$, and increase as $\frac{|S(\boldsymbol{Y})|}{m}$ decreases, so their length coincides with the marginal standard CI only when all parameters are selected.

An interesting question that arises from the analysis, is how well the conditional CIs perform in terms of sign-determination compared to their BY05-adjusted CI counterparts (any non equivariant CIs can be adjusted to control the FCR using the $\frac{|S(\boldsymbol{Y})|}{m}$ adjustment to the confidence level). The following Proposition shows that under certain conditions, the FCR CIs will always have more power for sign-determination compared to the conditional CIs.


\begin{theorem}\label{thm:SD-Conditional-BY05}
    Let $Y_i, \; i = 1, \ldots, m$ be the test statistics for parameters $\theta_i, \; i = 1, \ldots, m$.   Assume
 \begin{enumerate}
   \item Selection is based on a fixed threshold: $S(\boldsymbol{Y}) =
   \{i: |Y_i| > c\}$.
   \item $Y_i$ comes from  a unimodal location family, i.e.,  $Y_i\sim F_{\theta_i}$, with  distribution function $$F_{\theta_i}(y) = F(y - \theta_i),$$ where $F$ is the baseline unimodal distribution centered at 0.
 \end{enumerate}
Let $\mathcal I_{\pp, r}(Y;\alpha)$ and $\mathcal I^c_{\pp, r}(Y_i; \alpha )$ denote the marginal and conditional CIs, respectively, at level $\alpha$, where  $r\in [1,\infty)$ is the inflation ratio  between the acceptance region length of the (marginal or conditional) direction-preferring CIs and  standard CIs for $\theta\leq 0$. Recall that $r$ is a tuning parameter set by the analyst, and  $r=1$ corresponds to the  standard construction of marginal and conditional CIs.
Let  $t_0 = \mP_{\theta_i=0}(|Y_i|>c) = 2(1-F(c))$ be the probability of selecting a test statistic when the parameter value is zero.
 Then if  the fraction selected is at least $t_0$, i.e., $|S(\boldsymbol{Y})|/m\geq t_0$,  we have better sign determination in the preferred direction with the BY05-adjusted CIs, i.e., for  $Y_i>0$: if   $0\notin \mathcal I^c_{\pp, r}(Y_i; \alpha )$ then $0\notin \mathcal I_{\pp, r}(Y_i; \alpha |S(\boldsymbol{Y})|/m)$.
 % $$\mP\left(0\notin \mathcal I^c_{\pp, r}(Y_i; \alpha )\mid |S(\boldsymbol{Y})|/m\geq t_0 \right)\leq \mP\left(0\notin \mathcal I_{\pp, r}(Y_i; \alpha |S(\boldsymbol{Y})|/m)\mid |S(\boldsymbol{Y})|/m\geq t_0\right).$$
\end{theorem}
See Appendix \ref{app-proof-thm:SD-Conditional-BY05} for the proof, and Remark \ref{rem-2sided-SD-advantage-BY05} for a similar advantage of BY05-adjusted CIs over conditional CIs for standard (symmetric) CIs.


The sufficient condition for better sign determination with  the BY05-adjusted CIs holds for any $m$ whenever $t_0\leq 1/m.$ It also holds when $m$ is large enough, when the observations are independent or weakly dependent so that $\lim_{m\rightarrow \infty}|S(\boldsymbol{Y})|/m \geq t_0.$  We thus have the following corollary, see Appendix \ref{app-proof-cor:SD-Conditional-BY05} for the proof.

\begin{corollary}\label{cor:SD-Conditional-BY05}
    Under the assumptions of Theorem \ref{thm:SD-Conditional-BY05}, if $\lim_{m\rightarrow \infty}|S(\boldsymbol{Y})|/m \geq t_0,$ it follows that asymptotically for positive test statistics the sign determination is better with BY05-adjusted CIs:
    $$\mP\left(\{0\notin \mathcal I^c_{\pp, r}(Y_i; \alpha )\}\cap\{Y_i>0 \} \right)\leq \liminf_{m\rightarrow \infty} \mP\left(\{0\notin \mathcal I_{\pp, r}(Y_i; \alpha |S(\boldsymbol{Y})|/m)\}\cap\{Y_i>0 \}\right).$$
\end{corollary}

\begin{remark}\label{rem-2sided-SD-advantage-BY05}
    Consider the special case of standard two-sided CIs, obtained by setting  $\epsilon=\alpha/2$ in equation \eqref{eq:pp-marginal} or \eqref{eq:spcmp_acceptance}. In this case, an acceptance-region comparison similar to that used  in the proof of Theorem \ref{thm:SD-Conditional-BY05} implies an analogous statement for sign determination (via exclusion of $0$):
    \begin{itemize}
        \item If  the fraction selected is at least $t_0$, i.e., $|S(\boldsymbol{Y})|/m\geq t_0$,  then   $0\notin \mathcal I^c_{std}(Y_i; \alpha )$ implies $0\notin \mathcal I_{std}(Y_i; \alpha |S(\boldsymbol{Y})|/m)$.
        \item If $\lim_{m\rightarrow \infty}|S(\boldsymbol{Y})|/m \geq t_0,$ it follows that     $$\mP\left(0\notin \mathcal I^c_{std}(Y_i; \alpha ) \right)\leq \liminf_{m\rightarrow \infty} \mP\left(0\notin \mathcal I_{std}(Y_i; \alpha |S(\boldsymbol{Y})|/m)\right).$$
    \end{itemize}
\end{remark}


% \begin{proposition} \label{lemma:power}
%  Let $Y_i, \; i = 1, \ldots, m$ be random variables and assume,
%  \begin{enumerate}
%    \item The selection is based on a fixed threshold, $S(\boldsymbol{Y}) =
%    \{i: Y_i > t_i\}$.
%    \item $Y_i$ follow a location family distribution, $F_{\theta_i}(Y_i) = F(Y_i - \theta_i)$.
%  \end{enumerate}
%  Assume further that for each $i$, $$\mathbb{P} (|Y_i - \theta_i| > c) < \frac{1}{m}. $$
%   Then the sign determination probability of the standard BY05-adjusted
%  confidence interval, $\mathcal{I}_{\ns}^{BY}(Y_i, \alpha)$, is at least as
%  high as that of the equivalent conditional CI,
%  $\mathcal{I}_{\ns}^c(Y; \alpha)$, i.e.,  $$ \mathbb{P} \left(0 \notin \mathcal{I}_{\ns}^c(Y; \alpha) \right) \leq \mathbb{P} \left(0 \notin \mathcal{I}_{\ns}^{BY}(Y; \alpha) \right). $$

%  Moreover, as $m \to \infty$, the asymptotic sign-determination probability of
%  the standard BY05-adjusted CI remains at least as high as that of the
%  standard conditional CI:$$\mathbb{P} \left(0 \notin \mathcal{I}_{\ns}^c(Y; \alpha) \right) \leq \lim_{m \rightarrow \infty} \mathbb{P} \left(0 \notin \mathcal{I}_{\ns}^{BY}(Y; \alpha) \right). $$




% \end{proposition} The proof is given in the appendix \ref{proof:power}. For the  direction-preferring CI, a similar results hold for the preferred direction, see \cref{sect:pp_proof}.


\subsection{Simulation study}

We compare four properties of confidence intervals constructed after selection:
(i) interval length,
(ii) the marginal false coverage rate (mFCR, defined in \cref{eq:mfcr}),
(iii) the minimal effect size, defined as the smallest value in the CI consistent with the estimated sign,
and (iv) the proportion of parameters for which the CI determines a sign (i.e., CIs of the form $(0,\ldots)$ or $(\ldots,0)$).
We compare three CI procedures—MP, \pp, and standard—each constructed either conditionally on selection
or using marginal BY05 adjustment.
The BY05-adjusted CIs use confidence level
$1 - \frac{|S(\boldsymbol{Y})|}{m}\alpha$.

To study these properties, we simulate data $Y_i \sim N(\theta_i, 1)$ for $i = 1,\ldots,p$, with $p=20$.
The proportion of non-zero parameters $\theta_i$ takes values $0.05$ and $0.5$,
representing sparse and dense regimes, respectively. Additional settings are deferred to \Cref{sect:additional_fcr_sims} (increase number of parameters and various proportions of non-zero parameters).
All non-zero $\theta_i$ share a common effect size
$\theta \in \{-3,-2.5,\ldots,3\}$.
Dependence is introduced using an AR(1) correlation structure with
$\Sigma_{ij} = 0.7^{|i-j|}$.
Selection is performed using the rule $|Y_i| > 1.96$,
corresponding to a nominal two-sided 5\% threshold.

\Cref{fig:comparing_fcr_and_conditional_simulation} summarizes the results.
First, across almost all configurations, the conditional CIs are shorter than their BY05-adjusted counterparts.
At first glance, this may appear at odds with the fact that sign determination is uniformly higher for the BY05-adjusted CIs
(see \cref{thm:SD-Conditional-BY05}).
However, this difference is explained by the distinct mechanisms governing the two procedures.
When the observed estimate is sufficiently large, the conditional CI converges to the corresponding marginal CI,
whereas the BY05-adjusted CI remains inflated through its dependence on the proportion of selected parameters.
As a result, BY05-adjusted CIs may be longer even while producing sign determinations more frequently.

Second, conditional CIs control the mFCR across all configurations
(see \cref{prop:mfcr}),
whereas BY05-adjusted CIs may substantially exceed the nominal level,
particularly in sparse regimes and for weak signals.
In some settings, the mFCR under BY05 reaches values up to three times the target level.
This inflation diminishes as either the signal strength increases
or the proportion of non-null parameters grows.

Importantly, this behavior does not contradict the theoretical guarantees of the BY05 procedure.
While BY05-adjusted CIs may fail to control the mFCR,
they do control the FCR, as confirmed in \Cref{sect:additional_fcr_sims} and in additional setups reported in
\citet{tzviel2025benjamini}.
The discrepancy arises because the FCR assigns zero error to experiments in which no parameters are selected,
whereas the mFCR averages miscoverage only over experiments in which at least one parameter is selected.

Finally, the behavior of the minimal effect size depends strongly on the regime.
In the sparse setting, conditional CIs tend to yield larger minimal effect sizes,
reflecting stronger conditional evidence once selection occurs.
In contrast, in denser settings the BY05-adjusted CIs become competitive and may yield larger minimal effect sizes,
consistent with the reduced impact of the multiplicity adjustment.

\begin{figure}
 \centering

 %\textbf{ Evaluation of Conditional and BY05-Adjusted CIs Across Varying Proportions of $\theta_i \neq 0$}
 \par\medskip\includegraphics[width=0.7\paperwidth]{../validation/generated/manuscript_assets/fcr_cond_compare_combined.pdf}
 \caption{Comparison of conditional and BY05-adjusted confidence intervals at nominal 95\% coverage.
Data are generated as $Y_i \sim N(\theta_i,1)$ with AR(1) dependence
$Cor(Y_i,Y_j)=0.7^{|i-j|}$.
Columns correspond to the proportion of non-zero $\theta_i$,
and the x-axis shows the common non-zero effect size $\theta$.
Conditional CIs are typically shorter, while BY05-adjusted CIs achieve higher sign determination but may inflate mFCR in sparse regimes.}
 \label{fig:comparing_fcr_and_conditional_simulation}
\end{figure}


\section{Real Data Example} \label{sect:real_example}
The SURPASS-CVOT trial compared  major cardiovascular outcomes of Tirzepatide and Dulaglutide in participants with Type 2 Diabetes. It is an active-comparator-controlled, double-blind, trial for noninferiority with 13,299 patients with type 2 diabetes and established atherosclerotic cardiovascular disease. The primary endpoint is a composite of death from cardiovascular causes, myocardial infarction, or stroke. The secondary endpoints included individual components of the primary composite among other factors. They were analysed either by cox proportinal hazard models or by differences of proportions.
%Metabolic risk factors: Changes in glycated hemoglobin ($HbA_{1c}$), body weight, systolic blood pressure, and lipid levels.Renal outcomes: Change in estimated glomerular filtration rate (eGFR) in high-risk patients.Analysis Methods:Time-to-event: Analyzed using Cox proportional-hazards models.Competing Risks: Sensitivity analyses used the Fine-Gray model to account for noncardiovascular death.
A graphical testing approach was prespecified to evaluate sequentially the primary endpoint noninferiority, and then its superiority and the secondary endpoints' superiority while preserving a familywise type I error rate of 5%.

Tirzepatide was found noninferior to dulaglutide (hazard ratio, 0.92; 95.3\% CI, 0.83 to 1.01; $P=0.003$ for noninferiority) but did not meet the criterion for superiority ($P=0.09$). Hence all results for the secondary endpoints were reported using point estimates and 95\% CIs. $HbA_{1c}$ The trial authors explicitly noted that confidence intervals for secondary endpoints were not adjusted for multiplicity and should be used for exploratory purposes rather than definitive hypothesis testing. It is, however, hard to avoid noticing that some of them do not cover the no-effect value.

We apply direction-preferring confidence intervals to the SURPASS-CVOT ratio endpoints, controlled for their multiplicity. We demonstrate two methods for adjusting for selection: Conditional DP- confidence intervals and BY DP- adjusted confidence intervals.

\begin{figure}
 \centering
%\textbf{ Comparison of PP, standard and MP CIs in Real Data Example}\par \medskip
\includegraphics[width=0.8\paperwidth]{../validation/generated/manuscript_assets/surpass_forest.pdf}
 \caption{SURPASS-CVOT: Hazard ratio forest plot comparing direction-preferring and standard CIs for 7 ratio endpoints. Tirzepatide vs Dulaglutide, all CIs constructed at confidence level of $0.95$ and when applicable inflation parameter of $1.3$. Full results including difference endpoints are available in the supplementary table.}
 \label{fig:surpass_example}
\end{figure}



The CIs are depicted in Figure \ref{fig:surpass_example}. The direction-preferring CIs (BY DP- and Conditional DP-) provide tighter lower bounds for the hazard ratio compared to the standard and MP approaches, enabling better assessment of the magnitude of cardiovascular benefit. The conditional CIs are generally shorter than the BY05-adjusted CIs, and the direction-preferring variants show improved sign determination for endpoints where HR $< 1$ is preferred.

\section{Discussion} \label{sect:disc}

CIs are commonly used with hypothesis testing. Unlike CIs, hypothesis testing can indicate the direction or sign of a parameter but fails to convey the effect size and associated uncertainty in parameter estimation. This problem is exacerbated by 'selective inference,' which occurs when only certain parameters are selected among the reported. Considering the importance of adjusting CIs for selection, the question arises: which selection adjustment approach should be employed? These methods can be evaluated based on their flexibility and sign-determination capability. The simultaneous method is the most flexible, able to adjust any existing family of CIs and maintain control across any subset of selected parameters, albeit with the least power. The conditional probability control requires the construction of designated CIs but allows for subset selection while controlling the conditional coverage probability (the FCR and the mFCR), offering higher sign-determination capability compared to the simultaneous approach. Finally, the FCR control can be applied to any family of CIs and offers the highest sign-determination power. However, its controlling property is limited to the initially selected set of parameters; any further selection invalidates the FCR control.

Another consideration in construction of CIs is the sign-preference. Analysts can construct direction-preferring CIs by allocating the coverage probability $\alpha$ differently between the ends of the CIs. While this approach yields better minimum effect size estimation for parameters of the preferred sign, it can significantly reduce sign-determination power for the non-preferred sign. The suggested non-equivariant direction-preferring CIs strike a better balance between these two needs. For the non-preferred sign, the weak sign-determination is barely affected, while the estimation of the minimal effect size is reduced. However, the preferred sign benefits from higher sign-determination power and improved minimal effect size estimation.

Direction-preferring CIs may be particularly useful in secondary endpoint analysis in clinical trials where the analyst's interest lies in detecting additional beneficial endpoints. They also allow identification of potentially harmful endpoints, although they may provide less precise estimates of the extent of harm. Importantly, in clinical trials, it is common to report only a subset of secondary endpoints in subsequent studies. In such cases, using the conditional CI approach is recommended, as it ensures that statistical guarantees, such as coverage probability or FCR control, remain valid for the selected subset of parameters (as long as the selection is not based on the values of the estimator).

We emphasize that even though one direction is preferred in our construction, the selection is two sided, for example, if a symmetric 95\% confidence interval will not cover the value of no effect. \cite{tzviel2025benjamini} suggested an improvement for the selected parameters when the selection is based on passing a threshold in one direction, say only endpoints showing benefit to some degree.
Their intervals are similar to those proposed by Benjamini and Yekutieli (2005) on the inward end, and to the
marginal unadjusted CIs on the outward end. The centre of the suggested CI is a shrunk estimator of the selected parameter. This simple improvement is uniformly better for the one-directional selection, and suggest how to apply it for a two-directional selection. They prove that the FCR control for independent estimators and provide simulation evidence for its robustness under dependency.

For conditional CIs, we only considered selection when $|Y|$ is large.
In Appendix \ref{sect:conditional_os} we address the problem of selection of the form $Y>c$, where the resulting conditional CIs may become unattractively wide.
Conditional CIs have been studied for more general selection events \citep{fithian2014optimal}. As long as the conditional distribution of $Y$ is known, the direction-preferring approach can be applied. Extending this approach to other selection events is left for future work.


%\bibliographystyle{chicago}
\bibliography{references}


\appendix


\section{Complete Description of CIs} \label{sect:description_full}

The following section contains the full description of the confidence intervals.



\subsection{Standard}

\subsubsection{Conditional Setting}

\cite{weinstein2013selection} proposed the conditional confidence intervals counterpart to the standard marginal CI. The suggested acceptance region is,


\begin{equation} \label{eq:acceptance_shortest}
\Ac_{\ns}(\theta; \alpha)=
\begin{cases}
\begin{aligned}
& \left(q_\theta^c \left( \frac{\alpha}{2}\right), q_\theta^c\left(1 - \frac{\alpha}{2}\right) \right) /
 (-c, c),     & \quad 0 \leq \theta < \tilde{\theta}_1 \\
& \left(c, q_\theta^c(
1 - \alpha - \Fc(c)) \right),    &\quad \tilde{\theta}_1 \leq \theta < \tilde{\theta}_2 \\
& \left(l_{\ns}(\theta), q_\theta^c(1 - \alpha - l_{\ns}(\theta)) \right),     &\quad \tilde{\theta}_2 \leq \theta\\
\end{aligned}
\end{cases}.
\end{equation}

$\tilde{\theta}_1$ is the minimal value of $\theta$, such that $\Fc(-c) \leq \frac{\alpha}{2}$. $\tilde{\theta}_2$ is the minimal value of $\theta$, such that,

$$f^c_\theta(c) = f^c_\theta( q^c_{
1 - \alpha - F^c_\theta(c)}) .$$

Finally, $l_{\ns}$ is the solution for,

$$\Fc(l) + F^c_\theta(1 - \alpha - l(\theta)) = 1 - \alpha,$$

where $f_\theta^c(l_{\ns}(\theta) ) = f_\theta^c\left( q_\theta^c(1 - \alpha - l_{\ns}(\theta)) \right),$ as by the definition the two ends of the AR should have the same density. Since the acceptance region is symmetric, $-A_{\ns}(-\theta;\alpha) = A_{\ns}(\theta;\alpha)$, we give the $A_{\ns}(\theta;\alpha)$ only for $\theta \geq 0$.
The acceptance region is symmetric, that is, $\mathcal{A}$


The conditional standard CI is obtained by inverting the AR (\cref{eq:acceptance_shortest}),

\begin{equation} \label{eq:ci_shortest}
\mathcal{I}_{\Ac-\ns}(y)=
\begin{cases}
\begin{aligned}
& \left( a_1(y), b_3(y) \right),   & \quad c \leq y <q^c_{1 - \frac{\alpha}{2}} \\
& \left( a_2(y), b_3(y) \right),   & \quad q^c_{1 - \frac{\alpha}{2}} \leq \theta < q^c_{1 - \alpha - l_{\ns}(0)} \\
& \left( a_3(y), b_3(y) \right),  & \quad q^c_{1 - \alpha - l_{\ns}(0)} \leq \theta. \\
\end{aligned}
\end{cases}
\end{equation}

where $a_1$ is the $\theta$ which solves $q^c _{1 - \frac{\alpha}{2}} = y$, $a_2$ is $\theta$ that solves $q_\theta^c(
1 - \alpha - \Fc(c; \theta)) = y$, and $b_3$ is $\theta$ where $ (\Fc)^{-1}(1 - \alpha - l_{\ns}(\theta); \theta) = y$. Finally, $b_3$ is $\theta$ which solves $l_{\ns}(\theta) = y$.

The standard CI is symmetric with respect to $0$ if the underlying distribution of $Y$ is symmetric with respect to $\theta$, that is $-\mathcal{I}_{\ns}(-y) = \mathcal{I}_{\ns}(y)$.

\subsection{Modified Pratt (MP)}

\subsubsection{Marginal Setting} \label{sect:marginal_ci_pratt}

\cite{benjamini1998confidence} suggested the modified Pratt (MP) CI, where the idea is to bound the expected length of the acceptance region such it will never exceed $r$ time the length of the standard CI while achieving better power to determine the sign. This is achieved by inverting non-equivariant acceptance regions, which are constructed differently based on the value of $\theta$. The CI has an increased length compared to the standard CI in exchange for better sign determination.

The MP acceptance region and its topology-aware four-regime CI are generated from the validated package specification:
\input{../validation/generated/mp_marginal_equations.tex}

For $\epsilon = \alpha /2$ MP confidence interval coincides with the standard one, while for $\epsilon = 0$, the Pratt confidence interval is obtained \citep{benjamini1998confidence, pratt1961length}. If $r > 1$, the confidence interval weakly determines the sign (the interval contains one sign only including 0), for smaller $|Y|$ compared to the standard confidence interval (\cref{eq:ci_standard}).

For example, the normal-model weak sign-determination thresholds are generated from the topology-aware implementation and reported in the validation artifacts rather than entered manually.


\subsubsection{Conditional Setting}

Another CI introduced by \cite{weinstein2013selection} is the conditional modified Pratt CI. It inflates the nontruncated length of the conditional shortest acceptance region by $r$, improving sign determination at the expense of length.

The conditional MP interval is defined by formal inversion of its validated acceptance region. Its five qualitative regimes, transition values, and endpoint topology are generated together:
\input{../validation/generated/mp_conditional_equations.tex}

For $r=1$ the construction reduces to the conditional standard CI. The limiting $r=\infty$ case gives the conditional Pratt construction.

\subsection{Positive Preferring}

The direction-preferring confidence intervals are an adaptation of their respective MP confidence interval counterpart.

In both the marginal and conditional case, there are two differences: first, the confidence interval reverts to the standard CI, once the sign is determined, by both CIs. Second, $y$ intersect the acceptance regions of different regimes $\Ac(\theta; r)$ and $\Ac(\theta; 1)$, resulting in a difference in the confidence intervals compared to the conditional MP confidence interval.


\subsubsection{Conditional Setting} \label{sect:pp_ci}

The CI is taken as the convex hull of the confidence region obtained by the inversion of the acceptance region (\cref{eq:spcmp_acceptance}),

\begin{equation} \label{eq:spcmp_CI}
\mathcal{I}_{pp}(y; \alpha, \epsilon)=
\begin{cases}
\begin{aligned}
% negative values
& \big( u_2^{-1}(y; 1), & l_2^{-1}(y; 1) \big)    \quad      & \text{if } y < l_2(\theta^-_1; r) \\
& \big( u_2^{-1}(y; 1), & l_1^{-1}(y; r) \big)     \quad      & \text{if }  l_2(\theta^-_1; r) \leq y < l_1(0; r) \\
& \big( u_2^{-1}(y; 1), & 0 \big] \quad      &  \text{if } l_1(0; r) \leq y < l_1(0; 1) \\
& \big( u_2^{-1}(y; 1), & l_1^{-1}(y; r) \big)    \quad      &  \text{if } l_1(0; 1) \leq y < -c \\
% positive values
& \big( u_1^{-1}(y; r), & l_2^{-1}(y, 1) \big)    \quad      & \text{if } c \leq y < u_1(0; r) \\
& \big(0, & l_2^{-1}(y; 1) \big)  \quad   & \text{if }  u_1(0; r) \leq y < u_1(0; 1) \\
& \big( u_1^{-1}(y; r), & l_2^{-1}(y, 1) \big)     \quad      & \text{if }  u_1(0; 1) \leq y < u_2(0; 1) \\
& \big[ u_2^{-1}(y; r), & l_2^{-1}(y, 1) \big)     \quad      & \text{if}    \;u_2(0; 1) \geq y. \\
\end{aligned}
\end{cases}
\end{equation}


The inversion is similar to \cite{weinstein2013selection}.
$\theta^{-}_1=-\theta_1^*$, where $\theta_1^*$ is the generated conditional acceptance-region transition.


%$l_2(\theta^{-}_1; r)$, is the minimal lower-bound of the acceptance region for $\theta < 0$, since for smaller $\theta$ the acceptance region revert to the shortest acceptance region. By using the lower-bound of $\theta^{-}_1$, we ensure that the convex hull is taken (as $l_2(\theta^{-}_1; r) < l_2(\theta^{-}_1; 1)$).










\section{Sign Determination Comparison}

The cumulative conditional distribution of $Y||Y| > c$ can be written in terms of the non-conditional distribution $F_\theta$,

$$\Fc (y) = \begin{cases}
  F_\theta \left( y \right) / t_\theta(c)  & \text{if}   \; y < -c  \\
  \left(F_\theta \left(y \right) + 1 - t_\theta(c) \right) / t_\theta(c)  & \text{if}    \quad y > c.
\end{cases} $$

where $P(|Y| > c) = t_\theta(c) = 1 - F_\theta(c) + F_\theta (-c)$, the selection probability according to a selection threshold of $c$.

By inverting it, we obtain the quantile function,

\begin{equation} \label{eq:cond_quantile}
 \left( \Fc\right)^{-1} (p) = \begin{cases}
  F_\theta^{-1} \left( p \cdot t_\theta(c)\right) & \text{if} \;  p \leq \Fc(-c)  \\
  F_\theta^{-1} \left( p \cdot t_\theta(c) + 1 -t_\theta(c) \right) & \text{if} \;    p > \Fc(c).
\end{cases}
\end{equation}

\subsection{Proof of Theorem \ref{thm:SD-Conditional-BY05}}\label{app-proof-thm:SD-Conditional-BY05}
The positive sign is determined for any $Y$ that is above the upper bound on the acceptance region at $\theta=0$. Therefore,  we need to show that the upper bound  at $\theta=0$ for the conditional acceptance region at level $\alpha$ is at least as large as that of the marginal acceptance region at level $|S({\bf Y})|\alpha/m$.

To see this, note that  the upper bound of the marginal acceptance region at $\theta=0$, $\mathcal A_{\pp, r}(0; \tilde{\alpha})$,  is monotone decreasing in $\tilde{\alpha}$. Given that $|S({\bf Y})|/m\geq t_0$, it is enough to show that the upper bound  at $\theta=0$ for the conditional acceptance region at level $\alpha$ is at least as large as that of $\mathcal A_{\pp, r}(0; \alpha t_0)$.

The length of the marginal standard (shortest) acceptance region at level $\alpha t_0$ is $2q_{1-\alpha t_0/2}$.
The upper bound of $\mathcal A_{\pp, r}(0; \alpha t_0)$ is $q_{1-\alpha t_0+\epsilon},$ where $\epsilon$ is the solution to $q_{1-\alpha t_0+\epsilon}-q_{1-\epsilon} = r2q_{1-\alpha t_0/2}$.

The length of the conditional standard acceptance region at level $\alpha t_0$ is $2q_{1-\alpha t_0/2}-2c$, using \eqref{eq:cond_quantile}.
For the level $\alpha$ conditional acceptance region at $\theta=0$, again using \eqref{eq:cond_quantile}, the upper bound is $q_{1-\alpha t_0+\tilde{\epsilon}}$, where $\tilde{\epsilon}$ is the solution to $q_{1-\alpha t_0+\tilde{\epsilon}}-q_{1-\tilde{\epsilon}}-2c = r(2q_{1-\alpha t_0/2}-2c),$ i.e.,
$q_{1-\alpha t_0+\tilde{\epsilon}}-q_{1-\tilde{\epsilon}} = r2q_{1-\alpha t_0/2}-(2r-1)c.$
Since $r2q_{1-\alpha t_0/2}-(2r-1)c< r2q_{1-\alpha t_0/2}$, it follows that $\tilde{\epsilon}>\epsilon$. Hence, the upper bound  at $\theta=0$ for the conditional acceptance region at level $\alpha$ is at least as large as that of $\mathcal A_{\pp, r}(0; \alpha t_0)$.

\subsection{Proof of Corollary \ref{cor:SD-Conditional-BY05}}\label{app-proof-cor:SD-Conditional-BY05}



Since $\{|S(\boldsymbol{Y})|/m\geq t_0 \}\cap \{ 0\notin \mathcal I^c_{\pp, r}(Y_i; \alpha )\}\cap\{Y_i>0\}\subseteq \{ 0\notin \mathcal I_{\pp, r}(Y_i; \alpha |S(\boldsymbol{Y})|/m)\}\cap\{Y_i>0\},$ it follows that
\begin{eqnarray}
&& \mP\left(\{ 0\notin \mathcal I_{\pp, r}(Y_i; \alpha |S(\boldsymbol{Y})|/m)\}\cap\{Y_i>0\} \right) \nonumber \\ && \geq \mP\left( \{|S(\boldsymbol{Y})|/m\geq t_0 \}\cap \{ 0\notin \mathcal I^c_{\pp, r}(Y_i; \alpha )\}\cap\{Y_i>0\}\right)\nonumber \\
&&  \geq \mP\left( \{ 0\notin \mathcal I^c_{\pp, r}(Y_i; \alpha )\}\cap\{Y_i>0\}\right) - \mP \left( |S(\boldsymbol{Y})|/m< t_0\right) \nonumber
\end{eqnarray}
By taking $\liminf_{m\rightarrow \infty}$ on both sides, the right hand side reduces to  $\mP\left( \{ 0\notin \mathcal I^c_{\pp, r}(Y_i; \alpha )\}\cap\{Y_i>0\}\right)$ since $\liminf_{m\rightarrow \infty}(- \mP \left( |S(\boldsymbol{Y})|/m< t_0\right)) = 0.$



% \subsection{Proof of Lemma \ref{lemma:power}} \label{proof:power}

%  If $Y \notin \mathcal{A}(0; \alpha)$, then its sign is determined by the CI. We are left to show that the conditional acceptance region at $\theta = 0$, will always be larger than the BY05-adjusted acceptance-region.

% For a given selection threshold, $c$, we define $t_0(c) = \mathbb{P}(|Y_i - \theta_i| > c) = \mathbb{E} \frac{|S(Y - \theta)|}{m}$, that is, $t_0$ is the proportion of selected parameters under the global-null (all $\theta_i = 0$).

% The conditional acceptance-region is $$( \left( F^{c}_0\right)^{-1} \left(\beta_- \right), \left( F^{c}_0\right)^{-1} (1 - \beta_+) ),$$ where $\beta_- + \beta_+ = \alpha$.

% The determination of the sign corresponds to the acceptance region at $\theta = 0$.

% For the first condition, $\mathbb{P} (|Y_i - \theta_i| > c) < \frac{1}{m}$, we compare the conditional acceptance region,

% $$( \left( F^{c}_0\right)^{-1} \left(\beta_- \right), \left( F^{c}_0\right)^{-1} (1 - \beta_+) ) = \left( F_0^{-1} \left( \beta_- \cdot t_0(c) \right), F_0^{-1} \left(1 - \beta_+ \cdot t_0(c) \right) \right) .$$

% With the corresponding BY05-Adjusted acceptance region,
% $$ \left( F_0^{-1} \left(\beta_- \frac{k}{m} \right), F_0^{-1} \left(1 -\beta_+ \frac{k}{m} \right) \right). $$

% Since $\mathbb{P} (|Y_i - \theta_i| > c) < \frac{1}{m}$ and at least one parameter must be selected (otherwise, no CIs are constructed). Then the shortest acceptance region is, $$ \left( F_0^{-1} \left(\beta_- \frac{1}{m} \right), F_0^{-1} \left(1 -\beta_+ \frac{1}{m} \right) \right). $$ Since $t_0(c) \leq \frac{1}{m}$, then the BY05-adjusted acceptance region is always shorter thus having higher probability of sign-determination.

% For the second condition, $m \rightarrow \infty$, the shortest BY05-adjusted acceptance region occurs when all $\theta_i = 0$, implying that $\lim_{m \rightarrow \infty} \frac{k}{m} = t_0$. Thus by the continuous mapping theorem the BY acceptance region around $0$ is,

% $$\left( F_0^{-1} \left( \beta_- \cdot t_0 \right), F_0^{-1} \left(1 - \beta_+ \cdot t_0 \right) \right).$$

% According to the conditional quantile function (\cref{eq:cond_quantile}), these are equal to the conditional acceptance region since, $$\left(F^c_0 \right)^{-1} (p) = F^{-1}_0 \left( p \cdot t_0 (c)\right), $$ and the distributions are symmetric around $0$. This implies that only for the worst-case scenario where all $\theta_i = 0$, the BY acceptance region and the conditional acceptance region are equal,
% completing the proof.

% \subsection{Sign Determination Power for Direction Preferring CIs} \label{sect:pp_proof}

% Proposition \ref{lemma:power}, shows that the conditional acceptance region (around $\theta =0$) is longer than the FCR adjusted acceptance region for the same $\beta_-, \beta_+$.
% This implies that the standard and MP FCR CIs have better power for sign determination compared to the conditional CIs.
% For the conditional acceptance regions $\beta_-$ and $\beta_+$ are such that $\beta_- + \beta_+ = \alpha$, and

% $$ F_0^{-1} \left( 1 - \beta_+ \cdot t_0 \right) - F_0^{-1} \left( \beta_- \cdot t_0 \right) = 2 r \cdot F_0^{-1} \left( 1 - \frac{\alpha \cdot t_0}{2} \right) - 2c(r - 1). $$

% Note the subtraction of $2c$ from the length of the acceptance regions.
% CI. For the FCR adjusted PP $r$ (same as selecting some $\epsilon$) acceptance region, we solve,

% $$ F_0^{-1} \left( 1 - \beta_+ \cdot t_0 \right) - F_0^{-1} \left( \beta_- \cdot t_0 \right) = 2 r \cdot F_0^{-1} \left( 1 - \frac{\alpha \cdot t_0}{2} \right). $$

% This means that for the conditional CIs $\beta_+$ will be larger and $\beta_-$ lower, compared to the BY05-adjusted acceptance region, as the right hand side of the equation is smaller.

% Finally, this means that for the PP CIs, the BY05-adjusted ones will have better power for sign determination in the positive sign, and less power for the negative signs compared to the conditional CIs.

\section{Additional FCR vs Conditional Simulations}
\label{sect:additional_fcr_sims}

This appendix reports additional simulation results extending the main experiments
to different problem dimensions.
Specifically, we consider settings with $p=20$ and $p=50$ parameters,
while keeping the remaining aspects of the data-generating process unchanged.

Data are generated as $Y_i \sim N(\theta_i,1)$ with AR(1) dependence
$\Sigma_{ij} = 0.7^{|i-j|}$.
The proportion of non-zero parameters $\theta_i$ varies across configurations,
and all non-zero effects share a common magnitude $\theta$.
Selection is performed using the same threshold $|Y_i| > 1.96$ as in the main text.
We compare conditional confidence intervals and BY05-adjusted marginal confidence intervals
constructed using the MP, \pp, and standard procedures.

\Cref{fig:appendix_m20} and \Cref{fig:appendix_m50} summarize the results.
The qualitative patterns observed in the main text persist across both dimensions.
In particular, conditional confidence intervals remain shorter than their BY05-adjusted counterparts
across most configurations, while controlling the mFCR uniformly.
In contrast, BY05-adjusted intervals continue to exhibit inflated mFCR in sparse regimes,
with the inflation diminishing as the signal strength or proportion of non-null parameters increases.

Similarly, BY05-adjusted confidence intervals achieve a higher proportion of sign-determined parameters,
reflecting a higher frequency of selection rather than stronger conditional evidence.
Conditional confidence intervals yield fewer sign determinations,
but those determinations are associated with larger minimal effect sizes.
Overall, increasing the dimension from $p=20$ to $p=50$ does not materially alter the relative behavior
of the two approaches, indicating that the phenomena observed in the main text are not artifacts
of a particular problem size.

\begin{figure}[htbp]
\centering
\includegraphics[width=0.9\textwidth]{../validation/generated/manuscript_assets/fcr_cond_compare_combined_appendix_m20.pdf}
\caption{
Comparison of conditional and BY05-adjusted confidence intervals for $p=20$ parameters.
Data are generated as $Y_i \sim N(\theta_i,1)$ with AR(1) dependence
$Cor(Y_i,Y_j)=0.7^{|i-j|}$.
Columns correspond to the proportion of non-zero parameters,
and the x-axis shows the common non-zero effect size $\theta$.
Rows display (top to bottom) interval length, mFCR, minimal effect size,
and the proportion of sign-determined parameters.
The qualitative behavior mirrors the main-text results:
conditional CIs are typically shorter and control the mFCR,
while BY05-adjusted CIs yield higher sign determination but may inflate mFCR in sparse regimes.
}
\label{fig:appendix_m20}
\end{figure}

\begin{figure}[htbp]
\centering
\includegraphics[width=0.9\textwidth]{../validation/generated/manuscript_assets/fcr_cond_compare_combined_appendix_m50.pdf}
\caption{
Comparison of conditional and BY05-adjusted confidence intervals for $p=50$ parameters.
The simulation setup matches that of Figure~\ref{fig:appendix_m20},
with AR(1) dependence and a common non-zero effect size $\theta$.
Increasing the dimension does not qualitatively change the observed patterns:
conditional CIs remain shorter and control the mFCR,
whereas BY05-adjusted CIs achieve higher sign determination at the cost of mFCR inflation
in sparse settings.
}
\label{fig:appendix_m50}
\end{figure}
\section{One-Sided Conditional CIs} \label{sect:conditional_os}

An alternative to constructing direction-preferring conditional CIs, is to construct one-sided conditional CI for each side ($\mathcal{I}_{conditional}^+(Y_i; \beta^+), \mathcal{I}_{conditional}^-(Y_i; \beta^-)$) and distribute the error probability according to the analyst preferences. Given that $\beta^+ + \beta^- = \alpha$ the procedure will control the FCR at level $\alpha$.


Even without splitting the error probability between the two-sides, the one-sided CIs can be exceedingly long, especially when the sign is not determined. The one-sided conditional CIs are obtained by inverting the shortest one-sided AR. Let $Y|Y > c$ density, distribution and tail quantile function be denoted by $f^{c, +}_{\theta}(y)$, $F^{c,_+}_{\theta}(y)$ and $q^{c,+}_\theta(p)$ respectively.

The acceptance region is,

$$A^+_{cond-os}(\theta) = \{y: f^{c, +}_{\theta}(y) \geq \xi \}, $$

where $\xi$ is the maximal value such that $ \mathbb{P}(Y \in A^+_{cond-os}) = 1 -\alpha$. The AR can also be written as,

\begin{equation} \label{eq:acceptance_os_cond}
(\Ac)^+_{cond-os}(\theta; \alpha) =
\begin{cases}
\begin{aligned}
& \left( c, q^{c,+}_\theta( \alpha) \right) & \text{if } \theta < \tilde{\theta}^1_{os} \\
& \left( l^+_{cond-os}(\theta, \alpha), u^+_{cond-os}(\theta, \alpha) \right) & \text{if } \tilde{\theta}^1_{os} \leq \theta \\
\end{aligned}
\end{cases}
\end{equation}

The $\tilde{\theta}^1_{os} $ is a solution for,

$$ f^{c, +}_{\theta} \left( \q^{c,+} (\alpha) \right) = f^{c, +}_{\theta} \left( c \right), $$

Finally, to find $l^+_{cond-os}, u^+_{cond-os}$, solve the following equation system,

$$F^{c, +}_{\theta}(l^+_{cond-os}) + 1 - F^{c, +}_{\theta}( u^+_{cond-os}) = \alpha $$

and,

$$f^{c, +}_{\theta}(l^+_{cond-os}) = f^{c, +}_{\theta} ( u^+_{cond-os}). $$

The confidence interval is,

\begin{equation} \label{eq:ci_os_cond}
\mathcal{I}^+_{cond-os}(y; \alpha) =
\begin{cases}
\begin{aligned}
& \left(a_1, b_1 \right) & \text{if } y \leq q^{c, +}_{\theta} (\alpha; \tilde{\theta}^1_{os} ) \\
& \left(a_2, b_2 \right) & \text{if }y > q^{c, +}_{\theta} (\alpha; \tilde{\theta}^1_{os} )\\
\end{aligned}
\end{cases}
\end{equation}

where $a_1$ is the minimal $\theta$ which solves $q^{c, +}_{\theta}(\alpha) - y$, $a_2$ is the minimal $\theta$ which solves $ u^+_{cond-os}(\theta, \alpha) - y$ and finally, $b_2$ is the maximal $\theta$ which solves $l^+_{cond-os} - y$. Due to the condition on positive selection, for all negative $\theta$ there is probability mass for the positive values. This aligns with the findings of \cite{kivaranovic2021length}, who demonstrated that if the truncated area is unbounded, the expected length of the resulting confidence interval length will tend infinity in expectation. This is illustrated in Figure \ref{fig:os_ci_and_dens}.

\begin{figure} \label{fig:os_ci_and_dens}
 \centering
 \includegraphics[width=\textwidth]{../validation/generated/manuscript_assets/one_sided_selection.pdf}
 \caption{The density plots and CI of one-sided conditional CIs, $c=1.96, \alpha=0.05$. The one-sided conditional CIs are extremly wide when the sign is not determined, this is due to all of the probability mass being concentrated on the positive values, regardless to the value of $\theta$.}
\end{figure}






\end{document}
