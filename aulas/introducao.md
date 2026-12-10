# Conceitos básicos e Estabilidade

**Prof. Luciano Frezzato**  
Escola Politécnica — Universidade de São Paulo

---

## Sumário

1. Inversas de matrizes
2. Positividade
3. Convexidade
4. Transformação de congruência
5. Complemento de Schur
6. Desigualdades matriciais lineares (LMIs)
7. Estabilidade
8. Lema de Finsler
9. Lema da Projeção
10. Procedimento S

---

## 1. Inversas de matrizes

### 1.1. Definição

Uma matriz \(A\in\mathbb{R}^{n\times n}\) é **invertível** (ou não singular) se

\[
\det(A)\neq 0,
\]

ou, equivalentemente,

\[
\operatorname{posto}(A)=n.
\]

A inversa de uma matriz \(A\), denotada por \(A^{-1}\), é

\[
A^{-1}=\frac{1}{\det(A)}\operatorname{Adj}(A),
\tag{1}
\]

em que

\[
\operatorname{Adj}(A)=[\operatorname{Co}(A)]^\top
\]

e \(\operatorname{Co}(A)\) é a matriz cofatora. A inversa satisfaz

\[
AA^{-1}=A^{-1}A=I.
\]

### 1.2. Casos particulares

- A inversa de uma matriz ortogonal é igual à sua transposta:

\[
A^{-1}=A^\top.
\]

- A inversa de uma matriz unitária é igual à sua conjugada transposta:

\[
A^{-1}=A^*.
\]

- Para uma matriz \(A\in\mathbb{R}^{2\times2}\),

\[
A=
\begin{bmatrix}
a&b\\c&d
\end{bmatrix}
\quad\Longrightarrow\quad
A^{-1}=
\frac{1}{ad-bc}
\begin{bmatrix}
d&-b\\-c&a
\end{bmatrix}.
\tag{2}
\]

A expressão é válida quando \(ad-bc\neq0\).

### 1.3. Inversa de matrizes blocadas

Considere \(A\), \(B\), \(C\) e \(D\) matrizes de dimensões compatíveis, com \(A\) ou \(D\) quadrada.

**Se \(A\) é quadrada e não singular**, então

\[
\begin{bmatrix}
A&B\\C&D
\end{bmatrix}^{-1}
=
\begin{bmatrix}
A^{-1}+A^{-1}B\Delta^{-1}CA^{-1}&-A^{-1}B\Delta^{-1}\\
-\Delta^{-1}CA^{-1}&\Delta^{-1}
\end{bmatrix},
\tag{3}
\]

desde que

\[
\Delta=D-CA^{-1}B
\]

seja não singular.

**Se \(D\) é quadrada e não singular**, então

\[
\begin{bmatrix}
A&B\\C&D
\end{bmatrix}^{-1}
=
\begin{bmatrix}
\widehat{\Delta}^{-1}&-\widehat{\Delta}^{-1}BD^{-1}\\
-D^{-1}C\widehat{\Delta}^{-1}&
D^{-1}+D^{-1}C\widehat{\Delta}^{-1}BD^{-1}
\end{bmatrix},
\tag{4}
\]

desde que

\[
\widehat{\Delta}=A-BD^{-1}C
\]

seja não singular.

\(\Delta\) (\(\widehat{\Delta}\)) é chamado de **complemento de Schur** de \(A\) (\(D\)).

### 1.4. Fórmula de Woodbury

Se a matriz blocada

\[
\begin{bmatrix}A&B\\C&D\end{bmatrix}
\]

é não singular, então, pela fórmula de Woodbury (lema da inversão de matrizes),

\[
(A-BD^{-1}C)^{-1}
=A^{-1}+A^{-1}B(D-CA^{-1}B)^{-1}CA^{-1},
\tag{5}
\]

e

\[
(D-CA^{-1}B)^{-1}
=D^{-1}+D^{-1}C(A-BD^{-1}C)^{-1}BD^{-1}.
\tag{6}
\]

---

## 2. Positividade

### 2.1. Definições

Uma matriz hermitiana \(M\in\mathbb{C}^{n\times n}\) é **definida positiva** se, e somente se,

\[
z^*Mz>0,\qquad \forall z\in\mathbb{C}^n\setminus\{0\}.
\]

Uma matriz hermitiana \(M\in\mathbb{C}^{n\times n}\) é **semidefinida positiva** se, e somente se,

\[
z^*Mz\geq0,\qquad \forall z\in\mathbb{C}^n.
\]

Uma matriz hermitiana \(M\) é (semi)definida negativa se \(-M\) é (semi)definida positiva.

A positividade (semipositividade) de uma matriz hermitiana \(M\) pode ser verificada por meio de uma das seguintes afirmações equivalentes:

- Todos os autovalores de \(M\) são reais e positivos (não negativos).
- Os menores principais líderes de \(M\) são todos positivos (não negativos).
- Existe uma matriz invertível \(N\) (uma matriz não invertível \(N\), no caso semidefinido) tal que

\[
M=N^*N.
\]

### 2.2. Propriedades de matrizes definidas positivas

A notação

\[
A\succ0\quad(\text{ou }A\succeq0)
\]

indica que \(A\) é (semi)definida positiva.

Se uma matriz é definida positiva, então seus autovalores, traço, determinante e menores principais são todos positivos.

Seja \(A\in\mathbb{R}^{n\times n}\) definida positiva e \(T\in\mathbb{R}^{n\times m}\), com \(m\leq n\). Então:

- \(T^\top AT\) é semidefinida positiva, se \(\operatorname{posto}(T)<m\);
- \(T^\top AT\) é definida positiva se, e somente se, \(\operatorname{posto}(T)=m\).

Se \(A\) e \(B\) são duas matrizes definidas positivas, então:

\[
A\succeq B\ \Longrightarrow\ A-B\succeq0;
\]

\[
A\succeq B\ \Longleftrightarrow\ B^{-1}\succeq A^{-1};
\]

e, se \(A\succeq B\), então

\[
\det(A)\geq\det(B),
\qquad
\operatorname{Tr}(A)\geq\operatorname{Tr}(B).
\]

---

## 3. Convexidade

### 3.1. Funções convexas

Seja \(\Omega\subseteq\mathbb{R}^n\) um subconjunto convexo e seja \(f:\Omega\to\mathbb{R}\) uma função. A função \(f(\cdot)\) é dita **convexa** se, e somente se, para todo \(\alpha\in[0,1]\) e quaisquer \(x_1,x_2\in\Omega\),

\[
f(\alpha x_1+(1-\alpha)x_2)
\leq
\alpha f(x_1)+(1-\alpha)f(x_2).
\]

Alternativamente, suponha que \(f(\cdot)\) é diferenciável. Então, \(f(\cdot)\) é convexa se, e somente se, seu domínio é um conjunto convexo e

\[
f(x_2)\geq f(x_1)+\nabla f(x_1)^\top(x_2-x_1),
\]

para todo \(x_1,x_2\) pertencentes ao domínio de \(f(\cdot)\). \(\nabla f(x_1)\) é o gradiente da função calculado no ponto \(x_1\).

### 3.2. Conjuntos convexos

Um conjunto \(C\) é **convexo** se o segmento de reta entre quaisquer dois pontos do conjunto está totalmente contido em \(C\). Isto é, para quaisquer \(x_1,x_2\in C\) e \(\alpha\in[0,1]\),

\[
\alpha x_1+(1-\alpha)x_2\in C.
\]

Um conjunto \(C\) é um **cone** se, para todo \(x\in C\) e \(\alpha\geq0\), tem-se

\[
\alpha x\in C.
\]

Um **cone convexo** é um conjunto \(C\) tal que, para quaisquer \(x_1,x_2\in C\) e \(\alpha_1,\alpha_2\geq0\),

\[
\alpha_1x_1+\alpha_2x_2\in C.
\]

### 3.3. Envelope convexo

O **envelope convexo** (ou casca convexa) de um conjunto \(C\) é o conjunto de todas as combinações convexas de pontos em \(C\):

\[
\operatorname{conv}(C)=
\left\{
\sum_{i=1}^{n}\alpha_i x_i
\;\middle|\;
x_i\in C,\ \alpha_i\geq0,\ i=1,\ldots,n,\
\sum_{i=1}^{n}\alpha_i=1
\right\}.
\]

O envelope convexo possui as seguintes propriedades:

- \(\operatorname{conv}(C)\) é convexo;
- \(C\subseteq\operatorname{conv}(C)\);
- para todo conjunto convexo \(C'\), se \(C\subseteq C'\), então

\[
\operatorname{conv}(C)\subseteq C'.
\]

---

## 4. Transformação de congruência

Duas matrizes quadradas \(Q\) e \(R\) são ditas **congruentes** se existir uma matriz invertível \(T\) tal que

\[
Q=T^\top RT.
\]

Se \(Q\) e \(R\) forem matrizes simétricas e congruentes, então

\[
Q\succ0\quad\Longleftrightarrow\quad R\succ0.
\]

Se \(R\in\mathbb{R}^{n\times n}\) e \(T\in\mathbb{R}^{n\times m}\), com \(\operatorname{posto}(T)=m<n\), então

\[
R\succ0\quad\Longrightarrow\quad T^\top RT\succ0,
\]

mas a implicação inversa não é válida em geral:

\[
T^\top RT\succ0\quad\not\Longrightarrow\quad R\succ0.
\]

---

## 5. Complemento de Schur

Considere a matriz quadrada e simétrica

\[
M=
\begin{bmatrix}
A&B^\top\\
B&C
\end{bmatrix}.
\]

Se \(\det(A)\neq0\), o complemento de Schur de \(M\) em relação a \(A\) é

\[
C-BA^{-1}B^\top.
\]

Se \(\det(C)\neq0\), o complemento de Schur de \(M\) em relação a \(C\) é

\[
A-B^\top C^{-1}B.
\]

O complemento de Schur também pode ser visto como uma transformação de congruência. Por exemplo,

\[
M=
\begin{bmatrix}
I&0\\
BA^{-1}&I
\end{bmatrix}
\begin{bmatrix}
A&0\\
0&C-BA^{-1}B^\top
\end{bmatrix}
\begin{bmatrix}
I&A^{-1}B^\top\\
0&I
\end{bmatrix}.
\]

Logo,

\[
\det(M)=\det(A)\det(C-BA^{-1}B^\top).
\]

### 5.1. Propriedades

Para a matriz

\[
M=
\begin{bmatrix}
A&B^\top\\
B&C
\end{bmatrix},
\]

as seguintes propriedades são válidas:

1. \(M\succ(\prec)0\) se, e somente se, \(A\succ(\prec)0\) e

\[
C-BA^{-1}B^\top\succ(\prec)0.
\]

2. \(M\succ(\prec)0\) se, e somente se, \(C\succ(\prec)0\) e

\[
A-B^\top C^{-1}B\succ(\prec)0.
\]

3. Se \(A\succ(\prec)0\), então \(M\succeq(\preceq)0\) se, e somente se,

\[
C-BA^{-1}B^\top\succeq(\preceq)0.
\]

4. Se \(C\succ(\prec)0\), então \(M\succeq(\preceq)0\) se, e somente se,

\[
A-B^\top C^{-1}B\succeq(\preceq)0.
\]

---

## 6. Desigualdades Matriciais Lineares — LMIs

### 6.1. Definição

Uma **desigualdade matricial linear** (*Linear Matrix Inequality* — LMI) tem a forma

\[
F(\theta)\triangleq F_0+\sum_{i=1}^{N}\theta_iF_i\succ0,
\]

em que \(\theta\in\mathbb{R}^N\) é a variável e \(F_i=F_i^\top\in\mathbb{R}^{n\times n}\) são matrizes simétricas conhecidas.

A LMI \(F(\theta)\succ0\) significa que \(F(\theta)\) é definida positiva para todo \(\theta\), ou seja,

\[
x^\top F(\theta)x>0,
\qquad
\forall x\in\mathbb{R}^n\setminus\{0\}.
\]

A LMI \(F(\theta)\succ0\) é equivalente a um conjunto de \(n\) desigualdades polinomiais em \(\theta\), obtidas a partir da imposição de que os menores principais líderes de \(F(\theta)\) sejam todos positivos.

O conjunto

\[
\{\theta\mid F(\theta)\succ0\}
\]

é convexo.

### 6.2. Aplicações e resolução

- Muitos problemas de controle podem ser formulados como LMIs.
- Formular um problema em termos de LMIs equivale a resolver o problema.
- LMIs são restrições convexas.
- Existem algoritmos especializados (com convergência em tempo polinomial) para a resolução de LMIs, como LMI Control Toolbox (Matlab), SeDuMi, LMI Solver e MOSEK.
- LMIs também podem ser utilizadas em outras aplicações, como mecânica e otimização.

### 6.3. Análise de estabilidade por LMI

**Análise de Estabilidade (Lyapunov, 1892).**

O sistema

\[
\dot{x}=Ax
\]

é assintoticamente estável se, e somente se, existir \(P=P^\top\) tal que

\[
P\succ0,
\qquad
A^\top P+PA\prec0.
\]

### 6.4. Conversão pelo complemento de Schur

Desigualdades não convexas podem ser convertidas em LMIs por meio do complemento de Schur. Para blocos de dimensões compatíveis,

\[
\begin{bmatrix}
Q(\theta)&S(\theta)^\top\\
S(\theta)&R(\theta)
\end{bmatrix}\succ0
\]

é equivalente a

\[
R(\theta)\succ0,
\qquad
Q(\theta)-S(\theta)^\top R(\theta)^{-1}S(\theta)\succ0.
\]

**Exemplo 1 — Restrição sobre a norma de uma matriz.**

A restrição

\[
\|M(\theta)\|<1,
\]

em que \(\|\cdot\|\) representa o máximo valor singular e \(M(\theta)\in\mathbb{R}^{n\times m}\) depende afimemente de \(\theta\), pode ser representada pela LMI

\[
\begin{bmatrix}
I&M(\theta)\\
M(\theta)^\top&I
\end{bmatrix}\succ0.
\]

Isso ocorre porque

\[
\|M(\theta)\|<1
\quad\Longleftrightarrow\quad
I-M(\theta)M(\theta)^\top\succ0.
\]

O caso \(m=1\) reduz-se a uma desigualdade quadrática convencional em \(\theta\).

**Exemplo 2 — Restrição quadrática com matriz inversa.**

A restrição

\[
c(\theta)^\top P(\theta)^{-1}c(\theta)<1,
\]

com \(P(\theta)=P(\theta)^\top\succ0\) e \(c(\theta)\in\mathbb{R}^n\) dependendo de maneira afim de \(\theta\), pode ser expressa como

\[
\begin{bmatrix}
P(\theta)&c(\theta)\\
c(\theta)^\top&1
\end{bmatrix}\succ0.
\]

---

## 7. Estabilidade

### 7.1. Definições de estabilidade

#### Caso contínuo

Um sistema linear contínuo no tempo descrito por

\[
\dot{x}=Ax,\qquad A\in\mathbb{R}^{n\times n},
\]

é assintoticamente estável se qualquer uma das seguintes condições for satisfeita:

\[
\lim_{t\to\infty}x(t)=0,
\]

para qualquer condição inicial \(x(0)\) arbitrária; ou

\[
\max_i\operatorname{Re}\{\lambda_i(A)\}<0.
\]

#### Caso discreto

Um sistema linear discreto no tempo descrito por

\[
x_{k+1}=Ax_k,\qquad A\in\mathbb{R}^{n\times n},
\]

é assintoticamente estável se qualquer uma das seguintes condições for satisfeita:

\[
\lim_{k\to\infty}x_k=0,
\]

para qualquer condição inicial \(x_0\) arbitrária; ou

\[
\max_i|\lambda_i(A)|<1.
\]

### 7.2. Teorema de Lyapunov

Para um sistema

\[
\dot{x}=f(x)
\]

(\(x_{k+1}=f(x_k)\), no caso discreto), possuindo um ponto de equilíbrio na origem \(x^*=0\), se existir uma função candidata

\[
V(x):\mathbb{R}^n\to\mathbb{R}
\]

satisfazendo as restrições

\[
V(x)=0\quad\Longleftrightarrow\quad x=0,
\]

\[
V(x)>0,\qquad \forall x\neq0,
\]

e

\[
\dot V(x)=\frac{d}{dt}V(x)<0,\qquad \forall x\neq0,
\]

ou, no caso discreto,

\[
\Delta V(x_k)=V(x_{k+1})-V(x_k)<0,
\qquad \forall x_k\neq0,
\]

então \(V(x)\) é chamada de **função de Lyapunov** e o sistema é assintoticamente estável no sentido de Lyapunov.

No caso geral, encontrar uma função candidata de Lyapunov adequada é bastante complicado. Funções quadráticas são boas escolhas como possíveis candidatas.

### 7.3. Sistema linear contínuo

Para um sistema linear contínuo

\[
\dot{x}=Ax,
\]

escolhendo

\[
V(x)=x^\top Px,
\qquad P=P^\top
\]

a determinar, tem-se

\[
V(x)=x^\top Px>0,\quad\forall x\neq0
\quad\Longleftrightarrow\quad P\succ0.
\]

Além disso,

\[
\begin{aligned}
\dot V(x)
&=\dot{x}^\top Px+x^\top P\dot{x}\\
&=x^\top(A^\top P+PA)x<0
\end{aligned}
\]

se, e somente se,

\[
A^\top P+PA\prec0.
\]

Assim, o sistema \(\dot{x}=Ax\) é assintoticamente estável se, e somente se, existir \(P=P^\top\) tal que

\[
\boxed{P\succ0,\qquad A^\top P+PA\prec0.}
\]

### 7.4. Sistema linear discreto

Para um sistema linear discreto

\[
x_{k+1}=Ax_k,
\]

escolhendo

\[
V(x_k)=x_k^\top Px_k,
\qquad P=P^\top
\]

a determinar, tem-se

\[
V(x_k)=x_k^\top Px_k>0,\quad\forall x_k\neq0
\quad\Longleftrightarrow\quad P\succ0.
\]

A variação da função de Lyapunov é

\[
\begin{aligned}
\Delta V(x_k)
&=x_{k+1}^\top Px_{k+1}-x_k^\top Px_k\\
&=x_k^\top(A^\top PA-P)x_k<0,
\end{aligned}
\]

se, e somente se,

\[
A^\top PA-P\prec0.
\]

Assim, o sistema \(x_{k+1}=Ax_k\) é assintoticamente estável se, e somente se, existir \(P=P^\top\) tal que

\[
\boxed{P\succ0,\qquad A^\top PA-P\prec0.}
\]

Em geral, o Teorema de Lyapunov provê apenas uma condição suficiente para certificar a estabilidade de um sistema. Caso as restrições não sejam factíveis, nada se pode dizer sobre a estabilidade do sistema. Entretanto, para sistemas lineares invariantes no tempo, as condições do Teorema de Lyapunov são necessárias e suficientes para certificar a estabilidade do sistema.

### 7.5. Condições equivalentes

Existe \(P=P^\top\succ0\) tal que

\[
A^\top P+PA\prec0
\]

ou

\[
A^\top PA-P\prec0
\]

se, e somente se, existir \(W=W^\top\succ0\) tal que

\[
WA^\top+AW\prec0
\]

ou

\[
AWA^\top-W\prec0.
\]

**Esboço de prova.** Se \(P\) satisfaz a primeira LMI, então existe \(W=P^{-1}\) tal que

\[
W(A^\top P+PA)W=WA^\top+AW\prec0,
\]

e vice-versa.

Os autovalores de \(A\) e de \(A^\top\) são os mesmos. Portanto, \(A\) é estável se, e somente se, \(A^\top\) também o for.

### 7.6. Homogeneidade

Existe uma matriz \(P=P^\top\succ0\) tal que

\[
A^\top P+PA\prec0
\]

se, e somente se, existe uma matriz \(P=P^\top\succ0\) tal que

\[
A^\top P+PA\prec-\rho I,
\]

para todo \(\rho\geq0\).

**Prova.**

- \((\Leftarrow)\) Se

\[
A^\top P+PA+\rho I\prec0
\]

com \(\rho\) não negativo, então

\[
A^\top P+PA\prec0.
\]

- \((\Rightarrow)\) Seja \(P^\star\succ0\) a solução de

\[
A^\top P^\star+P^\star A\prec0
\]

e tome

\[
\lambda=\max_i\operatorname{Re}
\{\lambda_i(A^\top P^\star+P^\star A)\}.
\]

Defina \(\lambda^+=\lambda+\epsilon<0\), com \(\epsilon>0\) suficientemente pequeno. Considere, então,

\[
A^\top P+PA\prec-\rho I.
\]

Multiplicando os dois lados por \(-\lambda^+/\rho\), obtém-se

\[
A^\top\left(-\frac{\lambda^+}{\rho}P\right)
+
\left(-\frac{\lambda^+}{\rho}P\right)A
\prec\lambda^+I.
\]

Fazendo a mudança de variável

\[
\widetilde P=-\frac{\lambda^+}{\rho}P,
\]

tem-se

\[
A^\top\widetilde P+\widetilde PA\prec\lambda^+I.
\]

Finalmente, note que \(\widetilde P=P^\star\) garante

\[
A^\top P^\star+P^\star A
\preceq\lambda I
\prec\lambda^+I.
\]

---

## 8. Lema de Finsler

Considere \(\xi\in\mathbb{R}^n\), \(Q\in\mathbb{R}^{n\times n}\), \(B\in\mathbb{R}^{m\times n}\), com \(\operatorname{posto}(B)<n\), e \(B^\perp\) uma base para o espaço nulo de \(B\), ou seja,

\[
BB^\perp=0.
\]

As seguintes condições são equivalentes:

1. 

\[
\xi^\top Q\xi<0,\quad
\forall\xi\neq0:\ B\xi=0.
\]

2.

\[
B^{\perp\top}QB^\perp\prec0.
\]

3. Existe \(\mu\in\mathbb{R}\) tal que

\[
Q-\mu B^\top B\prec0.
\]

4. Existe \(X\in\mathbb{R}^{n\times m}\) tal que

\[
Q+XB+B^\top X^\top\prec0.
\]

### 8.1. Prova apresentada

**Equivalência \(1\Longleftrightarrow2\).** Todo \(\xi\) tal que \(B\xi=0\) pode ser escrito como

\[
\xi=B^\perp\varphi.
\]

Consequentemente, a condição 1 implica

\[
\varphi^\top B^{\perp\top}QB^\perp\varphi<0,
\qquad \forall\varphi\neq0,
\]

e, portanto,

\[
B^{\perp\top}QB^\perp\prec0.
\]

Reciprocamente, supondo válida a condição 2, para qualquer \(\varphi\neq0\),

\[
\varphi^\top B^{\perp\top}QB^\perp\varphi<0,
\]

o que implica a condição 1.

**Implicações \(3,4\Longrightarrow2\).** Multiplicando a condição 3 ou 4 à direita por \(B^\perp\) e à esquerda por \(B^{\perp\top}\), obtém-se a condição 2.

**Implicação \(2\Longrightarrow3\).** Suponha que a condição 2 seja verdadeira. Particione \(B\) em

\[
B=[\,B_\ell\quad B_r\,],
\]

com \(B_\ell\) e \(B_r\) de posto completo. Defina

\[
D=B_r^\top(B_rB_r^\top)^{-1}
(B_\ell^\top B_\ell)^{1/2}
\]

e aplique a transformação de congruência correspondente a

\[
\begin{bmatrix}D^\top\\B^\perp\end{bmatrix}
(Q-\mu B^\top B)
\begin{bmatrix}D&B^{\perp}\end{bmatrix}.
\]

Como \(B^{\perp\top}QB^\perp\) é negativa por hipótese, existe \(\mu\) suficientemente grande que garante a negatividade da matriz como um todo.

**Implicação \(3\Longrightarrow4\).** Escolha

\[
X=-\frac{\mu}{2}B^\top.
\]

---

## 9. Condições equivalentes para sistemas

### 9.1. Sistemas contínuos

Considere

\[
\dot{x}=Ax,\qquad
\xi=\begin{bmatrix}x\\\dot{x}\end{bmatrix},
\]

\[
B=\begin{bmatrix}A&-I\end{bmatrix},
\qquad
B^\perp=\begin{bmatrix}I\\A\end{bmatrix},
\qquad
Q=\begin{bmatrix}0&P\\P&0\end{bmatrix}.
\]

As condições equivalentes apresentadas são:

**1.** Existe \(P=P^\top\succ0\) tal que

\[
\begin{bmatrix}x\\\dot{x}\end{bmatrix}^{\!\top}
\begin{bmatrix}0&P\\P&0\end{bmatrix}
\begin{bmatrix}x\\\dot{x}\end{bmatrix}<0,
\]

para todo \(x,\dot{x}\neq0\) sujeito a

\[
\begin{bmatrix}A&-I\end{bmatrix}
\begin{bmatrix}x\\\dot{x}\end{bmatrix}=0.
\]

**2.** Existe \(P=P^\top\succ0\) tal que

\[
\begin{bmatrix}I&A^\top\\0&I\end{bmatrix}
\begin{bmatrix}0&P\\P&0\end{bmatrix}
\begin{bmatrix}I&0\\A&I\end{bmatrix}
=
A^\top P+PA\prec0.
\]

**3.** Existem \(\mu\in\mathbb{R}\) e \(P=P^\top\succ0\) tais que

\[
\begin{bmatrix}
-\mu A^\top A&\mu A^\top+P\\
\mu A+P&-\mu I
\end{bmatrix}\prec0.
\]

**4.** Existem \(X\in\mathbb{R}^{2n\times n}\) e \(P=P^\top\succ0\) tais que

\[
\begin{bmatrix}0&P\\P&0\end{bmatrix}
+
X\begin{bmatrix}A&-I\end{bmatrix}
+
\begin{bmatrix}A&-I\end{bmatrix}^{\!\top}X^\top
\prec0.
\]

### 9.2. Sistemas discretos

Considere

\[
x_{k+1}=Ax_k,\qquad
\xi=\begin{bmatrix}x_k\\x_{k+1}\end{bmatrix},
\]

\[
B=\begin{bmatrix}A&-I\end{bmatrix},
\qquad
B^\perp=\begin{bmatrix}I\\A\end{bmatrix},
\qquad
Q=\begin{bmatrix}-P&0\\0&P\end{bmatrix}.
\]

As condições equivalentes apresentadas são:

**1.** Existe \(P=P^\top\succ0\) tal que

\[
\begin{bmatrix}x_k\\x_{k+1}\end{bmatrix}^{\!\top}
\begin{bmatrix}-P&0\\0&P\end{bmatrix}
\begin{bmatrix}x_k\\x_{k+1}\end{bmatrix}<0,
\]

para todo \(x_k,x_{k+1}\neq0\) sujeito a

\[
\begin{bmatrix}A&-I\end{bmatrix}
\begin{bmatrix}x_k\\x_{k+1}\end{bmatrix}=0.
\]

**2.** Existe \(P=P^\top\succ0\) tal que

\[
\begin{bmatrix}I&A^\top\\0&I\end{bmatrix}
\begin{bmatrix}-P&0\\0&P\end{bmatrix}
\begin{bmatrix}I&0\\A&I\end{bmatrix}
=
A^\top PA-P\prec0.
\]

**3.** Existem \(\mu\in\mathbb{R}\) e \(P=P^\top\succ0\) tais que

\[
\begin{bmatrix}
-\mu A^\top A-P&\mu A^\top\\
\mu A&P-\mu I
\end{bmatrix}\prec0.
\]

**4.** Existem \(X\in\mathbb{R}^{2n\times n}\) e \(P=P^\top\succ0\) tais que

\[
\begin{bmatrix}-P&0\\0&P\end{bmatrix}
+
X\begin{bmatrix}A&-I\end{bmatrix}
+
\begin{bmatrix}A&-I\end{bmatrix}^{\!\top}X^\top
\prec0.
\]

### 9.3. Particionamento de multiplicadores

Definindo as partições \(F\in\mathbb{R}^{n\times n}\) e \(G\in\mathbb{R}^{n\times n}\) em \(X\),

\[
X=\begin{bmatrix}F\\G\end{bmatrix},
\]

a condição 4 pode ser escrita como a existência de \(F\), \(G\) e \(P=P^\top\succ0\) tais que, no **caso contínuo**,

\[
\begin{bmatrix}
FA+A^\top F^\top&P-F+A^\top G^\top\\
P+GA-F^\top&-G-G^\top
\end{bmatrix}\prec0,
\]

e, no **caso discreto**,

\[
\begin{bmatrix}
FA+A^\top F^\top-P&-F+A^\top G^\top\\
GA-F^\top&P-G-G^\top
\end{bmatrix}\prec0.
\]

---

## 10. Lema da Projeção

Dados \(Q=Q^\top\in\mathbb{R}^{n\times n}\), \(U\in\mathbb{R}^{m\times n}\) e \(V\in\mathbb{R}^{p\times n}\), existe \(X\in\mathbb{R}^{m\times p}\) tal que

\[
Q+U^\top XV+V^\top X^\top U\prec0
\]

se, e somente se,

\[
U^{\perp\top}QU^\perp\prec0
\qquad\text{e}\qquad
V^{\perp\top}QV^\perp\prec0,
\]

com

\[
UU^\perp=0,
\qquad
VV^\perp=0.
\]

Note que, escolhendo \(U=I\), recupera-se a equivalência \(2\Longleftrightarrow4\) do Lema de Finsler.

---

## 11. Procedimento S

Em algumas situações, deseja-se que uma forma quadrática seja positiva (ou negativa), sempre que outras formas quadráticas também o sejam.

### 11.1. Enunciado

Considere matrizes simétricas

\[
T_i=T_i^\top,\qquad i=0,1,\ldots,p,
\]

e suponha que se deseja garantir

\[
\zeta^\top T_0\zeta>0
\]

para todo \(\zeta\neq0\) tal que

\[
\zeta^\top T_i\zeta>0,
\qquad i=1,\ldots,p.
\tag{7}
\]

Se existirem escalares não negativos \(\tau_i\), \(i=1,\ldots,p\), tais que

\[
T_0-\sum_{i=1}^{p}\tau_iT_i\succ0,
\]

então a condição (7) é assegurada.

Surpreendentemente, a LMI resultante deste procedimento é, em geral, menos conservadora do que as LMIs originais.
