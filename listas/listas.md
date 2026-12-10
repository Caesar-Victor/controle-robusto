# PTC5920 - Controle de Sistemas Dinâmicos via Otimização
**Prof. Luciano Frezzato** (2025)

---

## Lista 01 - Conceitos Fundamentais

**1.1** Sabendo que $A$ e $\Delta$ são não singulares, verifique a validade da igualdade:
$$\begin{bmatrix} A & B \\ C & D \end{bmatrix}^{-1} = \begin{bmatrix} A^{-1} + A^{-1}B\Delta^{-1}CA^{-1} & -A^{-1}B\Delta^{-1} \\ -\Delta^{-1}CA^{-1} & \Delta^{-1} \end{bmatrix}, \quad \Delta = D - CA^{-1}B.$$

**1.2** Considere a matriz:
$$A = \begin{bmatrix} a & b \\ b & c \end{bmatrix}$$
Mostre que se $A$ é definida positiva, então $ac > |b|^{2}$.

**1.3** Mostre que o conjunto de matrizes $A \in \mathbb{R}^{n \times n}$ tais que $\text{Re}\{\lambda_{i}(A)\} \le 0, \; \forall i$ não é um conjunto convexo.

**1.4** Seja a desigualdade:
$$A^{\top}XA - \rho^{2}X + C^{\top}C < 0$$
com $X = X^{\top} > 0$ a variável de otimização do problema, $A$ e $C$ matrizes dadas e $\rho$ um escalar dado. Determine $T$ e $Q$ tais que:
$$T^{\top}QT = A^{\top}XA - \rho^{2}X + C^{\top}C$$

**1.5** Considere a matriz quadrada e simétrica $M$ dada por:
$$M = \begin{bmatrix} A & B \\ B^{\top} & C \end{bmatrix}$$
Suponha que $\det(A) \ne 0$. Reescreva $M$ no formato $T^{\top}QT$.

**1.6** Transforme a desigualdade a seguir em uma LMI nas variáveis de decisão $X = X^{\top}$, $Y = Y^{\top}$ e $Z = Z^{\top}$:
$$I > Y^{2} + (X - YZ)(I - Z^{2})^{-1}(X - ZY)$$

**1.7** Para $Q = 2I$ de dimensão apropriada e para a matriz $A$ dada a seguir, resolva a equação de Lyapunov contínua com o Matlab usando:

a) a função `lyap`;

b) as desigualdades $A^{\top}P + PA + Q < 0$ e $P > 0$;

c) as desigualdades $A^{\top}P + PA + Q < 0$ e $P > 0$ considerando a minimização do $\text{Tr}(P)$.

Compute os tempos de resolução para os três itens e o erro em relação à solução da equação de Lyapunov (norma de $P_{b,c} - P_{a}$):
$$A = \begin{bmatrix} 1 & -1 & -2 \\ 0 & -2 & -1 \\ 2 & 0 & -2 \end{bmatrix}$$

> **Dica:**
> ```matlab
> A = [ ... ];
> Q = [ ... ];
> 
> % Letra A
> tic;
> Pa = lyap(A', Q);
> toc;
> 
> P = sdpvar(3, 3, 'symmetric');
> LMIs = [A'*P + P*A + Q <= 0, P >= 0];
> 
> % Letra B
> tic;
> solvesdp(LMIs, [], sdpsettings('verbose', 0, 'solver', 'sedumi'));
> toc;
> 
> % Letra C
> tic;
> solvesdp(LMIs, trace(P), sdpsettings('verbose', 0, 'solver', 'sedumi'));
> toc;
> 
> P = double(P); % Retorna o valor de P
> ```

**1.8** Considere o resultado da questão 1.4 com $T^{\top}QT < 0$; determine uma desigualdade equivalente com variáveis adicionais utilizando o Lema de Finsler.

**1.9** As desigualdades $P > 0$, $P = P^{\top} \in \mathbb{R}^{n \times n}$ e $\mathcal{Q} + S + S^{\top} < 0$, $\mathcal{Q} = \mathcal{Q}^{\top} \in \mathbb{R}^{n \times n}$, podem ser representadas, aplicando o Lema da Projeção, por:
$$\begin{bmatrix} \mathcal{Q} + P - (W + W^{\top}) & S^{\top} + W^{\top} \\ S + W & -P \end{bmatrix} < 0$$
Para tal, defina quais são as matrizes (slide 29, Aula de Introdução) $\mathcal{U}$, $\mathcal{V}$ e $\Omega$. Apresente a condição no formato $\Omega + \mathcal{U}^{\top}\mathcal{X}\mathcal{V} + \mathcal{V}^{\top}\mathcal{X}^{\top}\mathcal{U} < 0$.

**1.10** Obtenha uma LMI aplicando o Procedimento S nas desigualdades:
$$\begin{bmatrix} \xi \\ \pi \end{bmatrix}^{\top} \begin{bmatrix} A^{\top}P + PA & PB \\ B^{\top}P & 0 \end{bmatrix} \begin{bmatrix} \xi \\ \pi \end{bmatrix} < 0, \quad \forall \xi : \pi^{\top}\pi \le \xi^{\top}C^{\top}C\xi.$$

---

## Lista 02 - Normas $\mathcal{H}_{\infty}$ e $\mathcal{H}_{2}$

**2.1** Calcule as normas $\mathcal{H}_{\infty}$ e $\mathcal{H}_{2}$ dos sistemas contínuos usando as respectivas definições. Compare os valores determinados com os obtidos por meio do comando `norm` do Matlab:
a) $\begin{cases} \dot{x} = -x + w \\ y = 2x \end{cases}$
b) $\begin{cases} \dot{x} = \begin{bmatrix} -1 & 0 \\ 0 & -2 \end{bmatrix}x + \begin{bmatrix} 1 \\ 1 \end{bmatrix}w \\ y = \begin{bmatrix} 1 & 1 \end{bmatrix}x \end{cases}$

**2.2** Determine as normas $\mathcal{H}_{\infty}$ e $\mathcal{H}_{2}$ dos sistemas discretos e compare com as normas obtidos com o comando `norm` do Matlab:

a) $\begin{cases} x(k+1) = 0.5x(k) + 2w(k) \\ y(k) = 5x(k) \end{cases}$

b) $\begin{cases} x(k+1) = \begin{bmatrix} 0.5 & 0 \\ 0 & 0.25 \end{bmatrix}x(k) + \begin{bmatrix} 0 \\ 1 \end{bmatrix}w(k) \\ y(k) = \begin{bmatrix} 1 & 1 \end{bmatrix}x(k) \end{cases}$

**2.3** Mostre que a existência de $P = P^{\top} > 0$ que satisfaz qualquer uma das condições abaixo garante $\|H(s)\|_{\infty} < \gamma$ para o sistema:
$$\dot{x}(t) = Ax(t) + Bw(t)$$
$$y(t) = Cx(t) + Dw(t) \qquad (1)$$

a) $A^{\top}P + PA + C^{\top}C + (PB + C^{\top}D)(\gamma^{2}I - D^{\top}D)^{-1}(B^{\top}P + D^{\top}C) < 0$

b) $\begin{bmatrix} A^{\top}P + PA + C^{\top}C & PB + C^{\top}D \\ B^{\top}P + D^{\top}C & D^{\top}D - \gamma^{2}I \end{bmatrix} < 0$

c) $\begin{bmatrix} A^{\top}P + PA + \gamma^{-2}C^{\top}C & PB + \gamma^{-2}C^{\top}D \\ B^{\top}P + \gamma^{-2}D^{\top}C & \gamma^{-2}D^{\top}D - I \end{bmatrix} < 0$

d) $\begin{bmatrix} A^{\top}P + PA & PB & C^{\top} \\ B^{\top}P & -\gamma^{2}I & D^{\top} \\ C & D & -I \end{bmatrix} < 0$

e) $\begin{bmatrix} A^{\top}P + PA & PB & C^{\top} \\ B^{\top}P & -I & D^{\top} \\ C & D & -\gamma^{2}I \end{bmatrix} < 0$

f) $\begin{bmatrix} A^{\top}P + PA & PB & C^{\top} \\ B^{\top}P & -\gamma^{2}I & D^{\top} \\ C & D & -\gamma^{2}I \end{bmatrix} < 0$

**2.4** Mostre que a existência de $P = P^{\top} > 0$ que satisfaz qualquer uma das condições abaixo garante $\|H(z)\|_{\infty} < \gamma$ para o sistema discreto:
$$x(k+1) = Ax(k) + Bw(k)$$
$$y(k) = Cx(k) + Dw(k) \qquad (2)$$

a) $A^{\top}PA - P + C^{\top}C + (A^{\top}PB + C^{\top}D)(\gamma^{2}I - B^{\top}PB - D^{\top}D)^{-1}(B^{\top}PA + D^{\top}C) < 0$

b) $\begin{bmatrix} A^{\top}PA - P + C^{\top}C & A^{\top}PB + C^{\top}D \\ B^{\top}PA + D^{\top}C & B^{\top}PB + D^{\top}D - \gamma^{2}I \end{bmatrix} < 0$

c) $\begin{bmatrix} A^{\top}PA - P + \gamma^{-2}C^{\top}C & A^{\top}PB + \gamma^{-2}C^{\top}D \\ B^{\top}PA + \gamma^{-2}D^{\top}C & B^{\top}PB + \gamma^{-2}D^{\top}D - I \end{bmatrix} < 0$

d) $\begin{bmatrix} P & A^{\top}P & 0 & C^{\top} \\ PA & P & PB & 0 \\ 0 & B^{\top}P & I & D^{\top} \\ C & 0 & D & \gamma^{2}I \end{bmatrix} > 0$

e) $\begin{bmatrix} P & A^{\top}P & 0 & C^{\top} \\ PA & P & PB & 0 \\ 0 & B^{\top}P & \gamma^{2}I & D^{\top} \\ C & 0 & D & I \end{bmatrix} > 0$

f) $\begin{bmatrix} P & A^{\top}P & 0 & C^{\top} \\ PA & P & PB & 0 \\ 0 & B^{\top}P & \gamma I & D^{\top} \\ C & 0 & D & \gamma I \end{bmatrix} > 0$

**2.5** No item f) do exercício anterior, aplique transformações de congruência para inverter as linhas e colunas 1 e 3, e as linhas e colunas 2 e 4.

**2.6** Mostre que a existência de $P = P^{\top} > 0$ que satisfaz qualquer uma das condições abaixo garante $\|H(s)\|_{2}^{2} < \rho$ para o sistema $\dot{x}(t) = Ax(t) + Bw(t)$, $y(t) = Cx(t)$:

a) $A^{\top}P + PA + C^{\top}C \le 0; \quad \rho \ge \text{Tr}(B^{\top}PB)$

b) $\begin{bmatrix} A^{\top}P + PA & C^{\top} \\ C & -I \end{bmatrix} \le 0; \quad \rho \ge \text{Tr}(B^{\top}PB)$

c) $A^{\top}P + PA + C^{\top}C \le 0; \quad \begin{bmatrix} \sigma I & B^{\top}P \\ PB & P \end{bmatrix} \ge 0; \quad \rho = \text{Tr}(\sigma I)$

d) $\begin{bmatrix} A^{\top}P + PA & C^{\top} \\ C & -I \end{bmatrix} \le 0; \quad \begin{bmatrix} X & B^{\top}P \\ PB & P \end{bmatrix} \ge 0; \quad \rho = \text{Tr}(X)$

e) $\begin{bmatrix} AP + PA^{\top} & B \\ B^{\top} & -I \end{bmatrix} \le 0; \quad \begin{bmatrix} \sigma I & CP \\ PC^{\top} & P \end{bmatrix} \ge 0; \quad \rho = \text{Tr}(\sigma I)$

**2.7** Mostre que a existência de $P = P^{\top} > 0$ que satisfaz qualquer uma das condições abaixo garante $\|H(z)\|_{2}^{2} < \rho$ para o sistema discreto $x(k+1) = Ax(k) + Bw(k)$, $y(k) = Cx(k)$:

a) $A^{\top}PA - P + C^{\top}C \le 0; \quad \rho \ge \text{Tr}(B^{\top}PB)$

b) $\begin{bmatrix} A^{\top}PA - P & C^{\top} \\ C & -I \end{bmatrix} \le 0; \quad \rho \ge \text{Tr}(B^{\top}PB)$

c) $A^{\top}PA - P + C^{\top}C \le 0; \quad \begin{bmatrix} \sigma I & B^{\top}P \\ PB & P \end{bmatrix} \ge 0; \quad \rho = \text{Tr}(\sigma I)$

d) $\begin{bmatrix} P & A^{\top}P & C^{\top} \\ PA & P & 0 \\ C & 0 & I \end{bmatrix} \ge 0; \quad \begin{bmatrix} X & B^{\top}P \\ PB & P \end{bmatrix} \ge 0; \quad \rho = \text{Tr}(X)$

e) $\begin{bmatrix} P & AP & B \\ P A^{\top} & P & 0 \\ B^{\top} & 0 & I \end{bmatrix} \ge 0; \quad \begin{bmatrix} \sigma I & CP \\ PC^{\top} & P \end{bmatrix} \ge 0; \quad \rho = \text{Tr}(\sigma I)$

**2.8** Seja o gramiano de controlabilidade de um sistema a tempo contínuo em termos de uma LMI:
$$AP + PA^{\top} + BB^{\top} < 0$$

a) Usando o Lema de Finsler, obtenha uma condição equivalente com variáveis de folga.

b) Usando novamente o Lema de Finsler, obtenha uma LMI equivalente à condição obtida em (a) com mais variáveis de folga.

**2.9** Faça um programa para o cálculo da norma $\mathcal{H}_{\infty}$ por meio de LMIs, usando as condições baseadas no *bounded real lemma* e as condições aumentadas (Finsler). Gere 10 sistemas estáveis de várias dimensões e compare os valores obtidos pelos programas com o resultado da rotina `norm` do Matlab. Repita para o caso discreto.

**2.10** Faça um programa para o cálculo da norma $\mathcal{H}_{2}$ por meio de LMIs, usando as condições baseadas nos gramianos de controlabilidade e de observabilidade e as condições aumentadas (Finsler). Gere 10 sistemas estáveis de várias dimensões e compare os valores obtidos pelos programas com o resultado da rotina `norm` do Matlab. Repita para o caso discreto.[cite: 295, 296, 297]

---

## Lista 03 - Incertezas

**3.1** Considere o sistema linear incerto contínuo no tempo $\dot{x} = A(\alpha)x, \; \alpha \in \Lambda_{N}$. Apresente as condições LMIs dependentes de parâmetros que garantem a estabilidade Hurwitz do sistema usando a função de Lyapunov:
$$V(x) = \begin{bmatrix} x^{\top} & \dot{x}^{\top} \end{bmatrix} \begin{bmatrix} P_{1} & P_{2} \\ P_{2}^{\top} & P_{3} \end{bmatrix} \begin{bmatrix} x \\ \dot{x} \end{bmatrix}$$

**3.2** Considere o sistema linear incerto discreto no tempo $x(k+1) = A(\alpha)x(k), \; \alpha \in \Lambda_{N}$. Apresente as condições LMIs dependentes de parâmetros que garantem a estabilidade Schur do sistema usando a função de Lyapunov:
$$V(x) = \begin{bmatrix} x(k)^{\top} & x(k+1)^{\top} \end{bmatrix} \begin{bmatrix} P_{1}(\alpha) & P_{2}(\alpha) \\ P_{2}(\alpha)^{\top} & P_{3}(\alpha) \end{bmatrix} \begin{bmatrix} x(k) \\ x(k+1) \end{bmatrix}$$

**3.3** O sistema:
$$\dot{x} = \begin{bmatrix} 0 & 1 \\ a & b \end{bmatrix}x,$$
com $a_{m} \le a \le a_{M}$ e $b_{m} \le b \le b_{M}$, pode ser representado como $\dot{x} = A(\alpha)x$. Escreva $A(\alpha)$ na forma politópica.

**3.4** Seja:
$$\dot{x} = \begin{bmatrix} -1 + \delta_{1} & 2 \\ -1 & -2 + \delta_{2} \end{bmatrix}x$$
um sistema com parâmetros incertos reais. Este sistema pode ser escrito como $\dot{x} = Ax + Bw$, $z = Cx$, $w = \Delta z$. Defina as matrizes $A$, $B$, $C$ e $\Delta$.

**3.5** Sejam os problemas de otimização:
* **P1:** Encontre $P \in \mathbb{R}^{n \times n}$ tal que $A(\alpha)^{\top}P + PA(\alpha) < 0, \; P > 0$;
* **P2:** Encontre $P(\alpha) \in \mathbb{R}^{n \times n}$ tal que $A(\alpha)^{\top}P(\alpha) + P(\alpha)A(\alpha) < 0, \; P(\alpha) > 0, \; \forall \alpha \in \Lambda_{N}$

sendo $\Lambda_{N}$ o simplex unitário de dimensão $N$. Comente sobre as diferenças entre os dois problemas de otimização.

**3.6** Seja o sistema incerto contínuo no tempo $\dot{x} = A(\alpha)x$, sendo $A(\alpha)$ uma matriz politópica, isto é:
$$A(\alpha) = \sum_{i=1}^{N} \alpha_{i}A_{i}, \quad \alpha \in \Lambda_{N}$$
cujos vértices $A_{i}, \; i = 1, \dots, N$ são conhecidos e $\Lambda_{N}$ é o simplex unitário dado por:
$$\Lambda_{N} \triangleq \left\{\xi \in \mathbb{R}^{N} : \sum_{i=1}^{N}\xi_{i} = 1, \; \xi_{i} \ge 0, \; i = 1, \dots, N\right\}$$
Elabore uma rotina em Matlab que trace o lugar das raízes da matriz $A(\alpha)$ testando diversos valores de $\alpha$ (malha fina). A rotina deve receber como entrada as matrizes $A_{i}$ em formato célula (`A{i}`). Escolha de uma maneira sistemática um número adequado de pontos $\alpha$ para que a "nuvem" represente o melhor possível todos os autovalores de $A(\alpha)$. Plote também os eixos real e imaginário. Como saída, a rotina deve fornecer o máximo valor da parte real dos autovalores.

**3.7** Faça um programa para gerar matrizes politópicas $A(\alpha)$ Hurwitz estáveis. Dados $n$ (número de estados), $N$ (número de vértices) e uma distância máxima do eixo real $d > 0$, o programa deve retornar uma matriz $A$ contendo os vértices $A_{i}$ em formato celular. O máximo valor da parte real dos autovalores de $A(\alpha)$ deve ser aproximadamente igual a $-d$.

**3.8** Gere matrizes politópicas estáveis para $n = 2, 3, 4$, $N = 2, 3, 4$ usando o programa de geração de politopos estáveis com $d = 0.05$ e plote os lugares das raízes.

**3.9** Estenda o código desenvolvido no exercício 3.6 para tratar matrizes politópicas associadas a sistemas discretos no tempo, isto é, $x(k+1) = A(\alpha)x(k)$. Além dos eixos real e imaginário, o círculo de raio unitário centrado na origem também deverá ser plotado. Como saída, a rotina deve fornecer o máximo valor absoluto dos autovalores.

**3.10** Faça um programa para gerar matrizes politópicas estáveis no caso discreto. Dados $n$ (número de estados), $N$ (número de vértices) e uma tolerância $0 < d < 1$, o programa deve retornar uma matriz $A$ (formato célula). O máximo valor absoluto dos autovalores de $A(\alpha)$ deve ser aproximadamente igual a $d$.[cite: 281, 282]

---

## Lista 04 - Relaxações LMIs

**4.1** Seja a matriz politópica $A(\alpha) = \alpha_{1}A_{1} + \alpha_{2}A_{2}$ e a matriz definida positiva $Q(\alpha) = Q(\alpha)^{\top} > 0$, $Q(\alpha) = \alpha_{1}Q_{1} + \alpha_{2}Q_{2}$, $\alpha_{1} + \alpha_{2} = 1$, $\alpha_{1} \ge 0$, $\alpha_{2} \ge 0$. Apresente um conjunto finito de LMIs para testar a condição:
$$A(\alpha)^{\top}P(\alpha) + P(\alpha)A(\alpha) + Q(\alpha) < 0$$
com $P(\alpha) = \alpha_{1}P_{1} + \alpha_{2}P_{2}$, $\alpha_{1} + \alpha_{2} = 1$, $\alpha_{1} \ge 0$, $\alpha_{2} \ge 0$.

**4.2** Seja o sistema linear incerto a tempo contínuo:
$$\dot{x} = A(\alpha)x, \quad A(\alpha) = \alpha_{1}^{2}A_{1} + \alpha_{1}\alpha_{2}A_{2} + \alpha_{2}^{2}A_{3} + A_{4}, \quad \alpha \in \Lambda_{2}$$
Apresente as condições LMIs que testam a Hurwitz estabilidade do sistema usando a função de Lyapunov quadrática, isto é, $v(x) = x^{\top}Px$.

**4.3** Utilizando o Teorema de Pólya, mostre condições LMIs menos conservadoras do que as apresentadas no exercício 4.2 para testar a Hurwitz estabilidade do sistema.

**4.4** Considere uma matriz incerta $A(\theta)$, associada ao sistema linear discreto no tempo $x(k+1) = A(\theta)x(k)$, dada por:
$$A(\theta) = A_{0} + \theta_{1}A_{1}, \quad |\theta_{1}| \le 1$$
a) Adotando as seguintes mudanças de variáveis $\alpha_{1} = (\theta_{1} + 1)/2$, $\alpha_{2} = 1 - \alpha_{1}$, $\alpha \in \Lambda_{2}$, apresente a nova matriz do sistema $A(\alpha)$.
b) Apresente a versão homogeneizada de $A(\alpha)$.
c) Adotando $P(\alpha) = P$ como matriz de Lyapunov, apresente o conjunto finito de LMIs que testam a existência dessa matriz de Lyapunov, certificando a estabilidade do sistema.

**4.5** Sejam $A$, $B$, $C$ e $D$ matrizes dadas e o seguinte sistema linear associado:
$$\dot{x} = (\alpha_{1}^{2}A + \beta_{1}B + C)x, \quad \alpha \in \Lambda_{2}, \; \beta \in \Lambda_{2}$$
sendo $\Lambda_{N}$ o simplex unitário de dimensão $N$. Obtenha a versão homogeneizada da matriz $A(\alpha, \beta)$.

**4.6** Apresente as condições LMIs que testam a Hurwitz estabilidade do sistema apresentado na questão anterior usando a função de Lyapunov $v(x) = x^{\top}Px$.

**4.7** Seja a LMI:
$$A^{\top}P_{1} + P_{1}A + A^{2^{\top}}P_{2}^{\top} + P_{2}A^{2} + A^{\top}(P_{2} + P_{2}^{\top})A + A^{2^{\top}}P_{3}A + A^{\top}P_{3}A^{2} < 0$$
em que $A$ é uma matriz dada e $P_{1} = P_{1}^{\top}$, $P_{2}$ e $P_{3} = P_{3}^{\top}$ são variáveis de otimização.
a) Reescreva a desigualdade na forma $\mathcal{B}^{\perp^{\top}}\Omega\mathcal{B}^{\perp} < 0$ sendo que $\Omega$ deve conter exclusivamente variáveis.
b) Determine $\mathcal{B}$ tal que $\mathcal{B}\mathcal{B}^{\perp} = 0$.

**4.8** Seja o sistema discreto:
$$x(k+1) = (\alpha_{1}A_{1} + \alpha_{2}A_{2})x$$
Apresente as LMIs que testam estabilidade Schur desse sistema usando $v(x(k)) = x(k)^{\top}(\alpha_{1}P_{1} + \alpha_{2}P_{2})x(k)$.

**4.9** Obtenha condições menos conservadoras (mais relaxadas) do que as apresentadas na questão 4.8.

**4.10** Sejam as LMIs dependentes de parâmetros:
$$A(\alpha)^{\top}P(\alpha) + P(\alpha)A(\alpha) < 0, \quad P(\alpha) > 0$$
Considerando $A(\alpha) = \alpha_{1}A_{1} + \alpha_{2}A_{2}$ e $P(\alpha) = \alpha_{1}^{2}P_{20} + P_{11} + \alpha_{2}^{2}P_{02}$:
a) Apresente um conjunto de LMIs para testar as desigualdades apresentadas.
b) Estenda o método para tratar o gramiano de observabilidade, isto é:
$$\begin{bmatrix} A(\alpha)^{\top}P(\alpha) + P(\alpha)A(\alpha) & C(\alpha)^{\top} \\ C(\alpha) & -I \end{bmatrix} < 0, \quad P(\alpha) > 0$$
com $C(\alpha) = \alpha_{1}C_{1} + \alpha_{2}C_{2}$.
---

## Lista 05 - Realimentação de Estados

**5.1** Considere a seguinte desigualdade matricial:
$$(A + BK)'P + P(A + BK) + (C + DK)'(C + DK) < 0$$
sendo $P$ e $K$ variáveis e $A$, $B$, $C$ e $D$ matrizes dadas. Usando transformações de congruência, complemento de Schur e mudança de variáveis, apresente uma desigualdade equivalente em termos de LMIs para computar o ganho $K$.

**5.2** Considere o problema de estabilização robusta de um conjunto de pares de matrizes $(A_{i}, B_{i}), \; i = 1, \dots, N$, isto é, a determinação de um ganho robusto $K$ tal que o sistema contínuo em malha fechada $\dot{x} = (A_{i} + B_{i}K)x$ seja assintoticamente estável $\forall i, \; i = 1, \dots, N$. Usando uma função quadrática de Lyapunov $v(x) = x'Px$, com $P = P' > 0$ constante, obtenha condições suficientes para a solução do problema em termos de LMIs.

**5.3** Obtenha condições suficientes para o sistema da questão 5.2, em termos de LMIs, assegurando que todos os autovalores de $A_{i} + B_{i}K$ possuem parte real estritamente menor do que $-3$.

**5.4** Mostre que existe $K$ tal que o sistema discreto $x(k+1) = Ax(k) + Bu(k)$ é estabilizável com a lei de controle $u(k) = Kx(k)$ se e somente se existirem matrizes $W = W' > 0$, $Z$ e $G$ de dimensões apropriadas tais que:
$$\begin{bmatrix} W & AG + BZ \\ * & G + G' - W \end{bmatrix} > 0$$

**5.5** Considere o problema de estabilização robusta de um conjunto de pares de matrizes $(A_{i}, B_{i}), \; i = 1, \dots, N$, isto é, a determinação de um ganho robusto $K$ tal que o sistema discreto em malha fechada $x(k+1) = (A_{i} + B_{i}K)x(k)$ seja assintoticamente estável $\forall i, \; i = 1, \dots, N$. Usando uma função quadrática de Lyapunov $v(x) = x'Px$, com $P = P' > 0$ constante, obtenha condições suficientes para a solução do problema em termos de LMIs.

**5.6** Obtenha condições suficientes para o sistema da questão anterior, em termos de LMIs, assegurando que todos os autovalores de $A_{i} + B_{i}K$ possuem valor absoluto estritamente menor do que $0,7$.

**5.7** Considere a seguinte desigualdade matricial:
$$\begin{bmatrix} P & (A + BK)'P \\ * & P \end{bmatrix} > 0$$
sendo $P$ e $K$ variáveis e $A$ e $B$ matrizes dadas. Usando apenas transformações de congruência e mudança de variáveis, apresente uma desigualdade equivalente em termos de LMIs para computar o ganho $K$.

**5.8** Seja o sistema linear cujas matrizes $(A, B)$ são dadas por:
$$A = \begin{bmatrix} -5 & 5 & 15 \\ 0 & -5 & 8 \\ 3 & 3 & -4 \end{bmatrix}, \quad B = \begin{bmatrix} 2 & 2 \\ 2 & 4 \\ 2 & 1 \end{bmatrix}.$$
Considerando o sistema contínuo no tempo, obtenha um ganho de realimentação de estados; programe o Teorema 1 da aula de Realimentação de Estados.

**5.9** Admitindo ainda um sistema contínuo com as matrizes fornecidas na questão anterior, obtenha os ganhos estabilizantes, adotando o Teorema 3, para $\xi \in \{0.001, 0.01, 0.1, 1, 10, 100\}$.

**5.10** Assumindo as matrizes do exercício 5.8 para um sistema discreto no tempo, determine um ganho de realimentação de estados; programe o Teorema 2 da aula de Realimentação de Estados.[cite: 285, 286]

---

## Lista 06 - Estimação e Filtragem

**6.1** Dado o sistema:
$$\dot{x}(t) = \begin{bmatrix} 0 & 1 \\ -2 & -4 \end{bmatrix}x(t), \quad y(t) = \begin{bmatrix} 0 & 1 \end{bmatrix}x(t).$$
Programe o Teorema 2 (aula de estimação e filtragem) para computar um ganho de observador de estados.

**6.2** Seja o sistema linear precisamente conhecido a tempo discreto:
$$x(k+1) = \begin{bmatrix} -0.9 & 1 \\ 0 & 0.9 \end{bmatrix}x(k) + \begin{bmatrix} -2 \\ 4 \end{bmatrix}w(k)$$
$$z(k) = \begin{bmatrix} 1 & 3 \end{bmatrix}x(k) + 2w(k) \qquad (1)$$
$$y(k) = \begin{bmatrix} -1 & -3 \end{bmatrix}x(k) + 0w(k) \qquad (2)$$
Obtenha o filtro $\mathcal{H}_{\infty}$ ótimo e o valor da norma.

**6.3** Existe uma solução ótima para filtros de ordem reduzida? Justifique.

**6.4** Admitindo o sistema:
$$\dot{x} = \begin{bmatrix} 0 & -1 \\ 1 & -0.5 \end{bmatrix}x + \begin{bmatrix} -2 & 0 \\ 1 & 0 \end{bmatrix}w$$
$$z = \begin{bmatrix} 1 & 0 \end{bmatrix}x$$
$$y = \begin{bmatrix} -100 & 100 \end{bmatrix}x + \begin{bmatrix} 0 & 1 \end{bmatrix}w$$
Obtenha o filtro $\mathcal{H}_{2}$ ótimo primal e o valor da norma.

**6.5** Considere o sistema dado no exercício anterior, calcule o filtro $\mathcal{H}_{2}$ ótimo dual e o valor da norma. Compare os resultados obtidos com os da questão anterior e justifique.

**6.6** A representação de estados do filtro ótimo $\mathcal{H}_{2}$ é única? Justifique.

**6.7** Programe as condições para síntese de filtro baseadas em estabilidade quadrática $\mathcal{H}_{2}$ (primal e dual), para sistemas contínuos com incerteza politópica. Teste com exemplos da literatura.

**6.8** Programe as condições para síntese de filtro baseadas em estabilidade quadrática $\mathcal{H}_{2}$ (primal e dual), para sistemas discretos com incerteza politópica. Teste com exemplos da literatura.

**6.9** Prove que as partições $U$ e $V$ dadas no Lema 5 (aula de estimação e filtragem) são não singulares.

**6.10** Programe as condições para síntese de filtro baseadas em estabilidade quadrática, casos contínuo e discreto, critério $\mathcal{H}_{\infty}$, para sistemas com incerteza politópica. Teste com exemplos da literatura.[cite: 287]

---

## Lista 07 - Realimentação de Saída

**7.1** A condição a seguir fornece um ganho por realimentação de saída:

> **Lema 1:** Se existirem $W_{o} = W_{o}' \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z_{o} \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
> $$W_{o} = \begin{bmatrix} W_{11} & 0 \\ 0 & W_{22} \end{bmatrix} > 0, \quad Z_{o} = \begin{bmatrix} Z_{11} & 0 \end{bmatrix}, \quad W_{11} \in \mathbb{R}^{n_{y} \times n_{y}}, \quad W_{22} \in \mathbb{R}^{(n_{x}-n_{y}) \times (n_{x}-n_{y})}$$
> $$\overline{A}W_{o} + W_{o}\overline{A}' + \overline{B}Z_{o} + Z_{o}'\overline{B}' < 0$$
> então $\overline{K} = Z_{o}W_{o}^{-1} = \begin{bmatrix} Z_{11}W_{11}^{-1} & 0_{n_{u} \times (n_{x}-n_{y})} \end{bmatrix}$ estabiliza o sistema transformado e $L = Z_{11}W_{11}^{-1}$ é um ganho estabilizante de realimentação de saída para o sistema original.

Programe o Lema 1 e determine um ganho estabilizante $u(t) = Ly(t)$ para o sistema linear $\dot{x}(t) = Ax(t) + Bu(t)$, $y(t) = Cx(t)$ para os casos:

a) $A = \begin{bmatrix} 1 & 1 \\ 5 & -2 \end{bmatrix}, \quad B = \begin{bmatrix} 3 \\ 2 \end{bmatrix}, \quad C = \begin{bmatrix} 1 & 0 \end{bmatrix}.$

b) $A = \begin{bmatrix} -4 & -7 & 2 \\ 0 & -4 & -2 \\ -3 & 2 & 0 \end{bmatrix}, \quad B = \begin{bmatrix} 1 \\ 0 \\ 1 \end{bmatrix}, \quad C = \begin{bmatrix} 1 & 0 & 0 \end{bmatrix}.$

c) $A = \begin{bmatrix} -1 & 2 & 7 \\ 3 & -2 & 0 \\ -3 & -4 & -1 \end{bmatrix}, \quad B = \begin{bmatrix} -1 & -1 \\ -1 & -2 \\ 2 & -1 \end{bmatrix}, \quad C = \begin{bmatrix} 1 & 0 & 0 \end{bmatrix}.$

**7.2** Repita o exercício anterior para as matrizes $(A, B, C)$ dadas por:

a) $A = \begin{bmatrix} -7 & -2 & 2 \\ 0 & -6 & 4 \\ -1 & 1 & -1 \end{bmatrix}, \quad B = \begin{bmatrix} 2 \\ 1 \\ 0 \end{bmatrix}, \quad C = \begin{bmatrix} 2 & 0 & 3 \\ 1 & -5 & 2 \end{bmatrix}$

b) $A = \begin{bmatrix} -4 & -7 & -11 & -3 \\ 2 & -4 & -1 & -4 \\ 5 & -3 & -1 & 5 \\ -5 & 7 & -2 & 2 \end{bmatrix}, \quad B = \begin{bmatrix} -2 & 0 \\ -1 & 0 \\ -1 & -1 \\ 1 & -2 \end{bmatrix}, \quad C = \begin{bmatrix} 2 & 0 & 2 & 1 \end{bmatrix}$

Note que para aplicar as condições do Lema 2 nesses casos é necessário transformar o sistema de modo que a matriz $C$ fique na forma $C = \begin{bmatrix} I & 0_{p \times (n-p)} \end{bmatrix}$. Sugestão de transformação: $T^{-1} = \begin{bmatrix} C'(CC')^{-1} & C^{\perp} \end{bmatrix}$, sendo $C^{\perp}$ uma base para o espaço nulo de $C$.

**7.3** Adapte as condições do Lema 2 para trabalhar com sistemas incertos politópicos considerando $A \rightarrow A_{i}$, $B \rightarrow B_{i}$, $C \rightarrow C_{i}$, $P \rightarrow P_{i}$. Encontre um ganho estabilizante por realimentação de saída para as seguintes matrizes:
$$A_{1} = \begin{bmatrix} -6 & -6 & -1 \\ -4 & 0 & 3 \\ -6 & -1 & 0 \end{bmatrix}, \quad A_{2} = \begin{bmatrix} 0 & -4 & 7 \\ 2 & 0 & -1 \\ -2 & -2 & -4 \end{bmatrix}, \quad B_{1} = \begin{bmatrix} 0 \\ 3 \\ 3 \end{bmatrix}, \quad B_{2} = \begin{bmatrix} -2 \\ 0 \\ 1 \end{bmatrix}, \quad C_{1} = C_{2} = \begin{bmatrix} 1 & 0 & 0 \end{bmatrix}.$$

**7.4** Programe as condições do Lema 3 (aula de realimentação de saída) para tratar do problema de realimentação estática de saída do sistema discreto $x(k+1) = Ax(k) + Bu(k)$, $y(k) = Cx(k)$. Aplique as condições nas matrizes:

a) $A = \begin{bmatrix} 4 & 0 \\ -2 & 0 \end{bmatrix}, \quad B = \begin{bmatrix} -1 \\ 4 \end{bmatrix}, \quad C = \begin{bmatrix} 1 & 0 \end{bmatrix}$

b) $A = \begin{bmatrix} 0 & 2 & 0 \\ 0 & 0 & 0 \\ -2 & 0 & 0 \end{bmatrix}, \quad B = \begin{bmatrix} 0 \\ 0 \\ 2 \end{bmatrix}, \quad C = \begin{bmatrix} 1 & 0 & 0 \end{bmatrix}.$

c) $A = \begin{bmatrix} 3 & 3 & 3 \\ -3 & 0 & -1 \\ 2 & -1 & 0 \end{bmatrix}, \quad B = \begin{bmatrix} -2 & 1 \\ 4 & -1 \\ 0 & 3 \end{bmatrix}, \quad C = \begin{bmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \end{bmatrix}$

**7.5** Faça o exercício anterior considerando as matrizes:

a) $A = \begin{bmatrix} 1 & 0 & 0 & -1 \\ -1 & 0 & 0 & 0 \\ 0 & 0 & 0 & 0 \\ -1 & 0 & -1 & -1 \end{bmatrix}, \quad B = \begin{bmatrix} -1 & 2 \\ -1 & 1 \\ 1 & -1 \\ 1 & 0 \end{bmatrix}, \quad C = \begin{bmatrix} -2 & 3 & 0 & -3 \\ 1 & 1 & 1 & 4 \end{bmatrix}$

b) $A = \begin{bmatrix} 1 & 0 & 0 & -1 \\ -1 & 0 & 0 & 0 \\ 0 & 0 & 0 & 0 \\ -1 & 0 & -1 & -1 \end{bmatrix}, \quad B = \begin{bmatrix} -1 & 2 \\ -1 & 1 \\ 1 & -1 \\ 1 & 0 \end{bmatrix}, \quad C = \begin{bmatrix} 0 & -1 & -1 & -1 \\ 2 & 1 & 0 & 1 \end{bmatrix}$

Use a transformação: $T^{-1} = \begin{bmatrix} C'(CC')^{-1} & C^{\perp} \end{bmatrix}$.

**7.6** Implemente um algoritmo em dois passos, baseado no Lema 5 (aula de realimentação de saída), tendo como entrada um ganho estabilizante de realimentação de estados, e verifique os resultados para os sistemas apresentados nos exercícios 7.4 e 7.5.

**7.7** A partir das desigualdades e igualdade:
$$\begin{bmatrix} T'G^{-1} & 0 & 0 \\ * & T'G^{-1} & 0 \\ * & * & I \end{bmatrix} \begin{bmatrix} W & A_{cl}'G' & C_{cl}' \\ * & G + G' - W & 0_{n \times p} \\ * & * & I_{p} \end{bmatrix} \begin{bmatrix} G^{-1}T & 0 & 0 \\ * & G^{-1}T & 0 \\ * & * & I \end{bmatrix} > 0,$$
$$\begin{bmatrix} I & 0 \\ 0 & T'G^{-1} \end{bmatrix} \begin{bmatrix} Z & B_{cl}'G' \\ * & G + G' - W \end{bmatrix} \begin{bmatrix} I & 0 \\ 0 & G^{-1}T \end{bmatrix} > 0,$$
$$D_{cl} = 0$$
determine as LMIs/LMEs para o projeto de realimentação dinâmica de saída $\mathcal{H}_{2}$ de ordem completa. Use as transformações de congruência e mudanças de variáveis vistas na aula. Use as seguintes partições para a matriz $G'$ (e sua inversa):
$$G' = \begin{bmatrix} Y' & ? \\ V' & ? \end{bmatrix}, \quad G^{-1} = \begin{bmatrix} X & ? \\ U & ? \end{bmatrix}, \quad T = \begin{bmatrix} I & Y' \\ 0 & V' \end{bmatrix}$$

**7.8** Seja um sistema linear contínuo no tempo com as seguintes matrizes:
$$A = \begin{bmatrix} 0 & 2 & 0 & 0 \\ -1 & 2 & 0 & 1 \\ 0 & -1 & -1 & 2 \\ 2 & 0 & -1 & 0 \end{bmatrix}, \quad B_{w} = \begin{bmatrix} 0 & 1 & 0 \\ 1 & -1 & 0 \\ 0 & -1 & -2 \\ 2 & 1 & 0 \end{bmatrix}, \quad B_{u} = \begin{bmatrix} 1 & -1 \\ -1 & 0 \\ -1 & 0 \\ 0 & 1 \end{bmatrix}$$
$$C_{z} = \begin{bmatrix} 0 & -1 & 2 & 1 \end{bmatrix}, \quad C_{y} = \begin{bmatrix} -1 & 0 & -1 & 0 \\ 1 & 1 & 2 & -2 \end{bmatrix}, \quad D_{zw} = \begin{bmatrix} 0 & 0 & 0 \end{bmatrix}, \quad D_{zu} = \begin{bmatrix} 0 & 1 \end{bmatrix}, \quad D_{y} = \begin{bmatrix} 0 & 1 & 1 \\ 1 & 1 & -1 \end{bmatrix}$$
Determine os controladores ótimos $\mathcal{H}_{2}$ e $\mathcal{H}_{\infty}$ de ordem completa.

**7.9** Seja um sistema linear discreto no tempo com as seguintes matrizes:
$$A = \begin{bmatrix} 0 & 0 & -1 \\ 0 & 0 & 0 \\ 0 & 1 & 1 \end{bmatrix}, \quad B_{w} = \begin{bmatrix} 1 \\ 1 \\ 1 \end{bmatrix}, \quad B_{u} = \begin{bmatrix} 1 & 1 \\ -1 & 0 \\ 0 & 2 \end{bmatrix}, \quad C_{z} = \begin{bmatrix} 1 & -1 & 0 \\ 0 & -2 & -1 \end{bmatrix}$$
$$C_{y} = \begin{bmatrix} -1 & -1 & 1 \end{bmatrix}, \quad D_{zw} = \begin{bmatrix} 0 \\ 0 \end{bmatrix}, \quad D_{zu} = \begin{bmatrix} -1 & -1 \\ 1 & 0 \end{bmatrix}, \quad D_{y} = [1].$$
Determine os controladores ótimos $\mathcal{H}_{2}$ e $\mathcal{H}_{\infty}$ de ordem completa.

**7.10** As matrizes $A_{c}$, $B_{c}$, $C_{c}$ e $D_{c}$ do controlador podem ser obtidas como solução de um problema de realimentação estática de saída. Para isto, mostre como o sistema aumentado a seguir deve ser reescrito:
$$\begin{bmatrix} \delta[x] \\ \delta[x_{c}] \end{bmatrix} = \begin{bmatrix} A + BD_{c}C & BC_{c} \\ B_{c}C & A_{c} \end{bmatrix} \begin{bmatrix} x \\ x_{c} \end{bmatrix}$$

---

## Lista 08 - Sistemas Variantes no Tempo

**8.1** Gere os vetores $h^{j}$ que definem os vértices do politopo $\mathcal{D}$, que representa o espaço no qual o vetor $\begin{bmatrix} \dot{\alpha}_{1}(t) & \dot{\alpha}_{2}(t) & \dot{\alpha}_{3}(t) \end{bmatrix}'$ pode assumir valores, usando os limitantes:
$$-1 \le \dot{\alpha}_{1}(t) \le 1, \quad -1 \le \dot{\alpha}_{2}(t) \le 2, \quad -2 \le \dot{\alpha}_{3}(t) \le 3.$$

**8.2** Usando as condições suficientes do Teorema 2 (aula de sistemas variantes no tempo), determine o maior valor de $\gamma$ tal que o sistema linear variante no tempo:
$$\dot{x}(t) = \left(\alpha_{1}(t)\begin{bmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ -1 & -3 & -2 \end{bmatrix} + \alpha_{2}(t)\begin{bmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ -1 & -23 & -2 \end{bmatrix}\right)x(t)$$
seja robustamente estável para as seguintes taxas de variação:
$$-\gamma \le \dot{\alpha}_{1}(t) \le \gamma, \quad -\gamma \le \dot{\alpha}_{2}(t) \le \gamma, \quad \alpha(t) \in \Lambda_{2}, \; \forall t \ge 0.$$

**8.3** Adapte as condições do Lema 1 (aula de relaxações LMIs) para tratar o caso variante no tempo. Programe as LMIs resultantes e aplique no sistema linear variante no tempo do exercício anterior para descobrir o maior valor de $\gamma$ admissível por essa condição.

**8.4** Faça as variáveis de folga da condição desenvolvida no exercício anterior dependerem linearmente de $\alpha$ e repita o exercício. Os resultados foram menos conservadores?

**8.5** Utilizando o *Multi-Parametric Toolbox* (`https://www.mpt3.org/`), desenvolva um programa em Matlab que construa os vetores $h^{j}$ para um sistema politópico com um número arbitrário de vértices. Utilize a rotina `Polyhedron` para construir os vértices $h^{j}$ a partir das restrições lineares $A_{i}x \le b_{i}$ e $A_{e}x = b_{e}$ obtidas a partir dos limitantes de $\dot{\alpha}_{i}$ e da soma $\dot{\alpha}_{1} + \dot{\alpha}_{2} + \dots + \dot{\alpha}_{n} = 0$.

**8.6** Gere 100 politopos aleatórios estáveis de $N = 3$ vértices e aplique as condições usadas nos exercícios 8.2, 8.3 e 8.4 para determinar o maior valor de $\gamma$ tal que os sistemas sejam robustamente estáveis para $|\dot{\alpha}_{i}| \le \gamma$. Na média, qual condição foi a menos conservadora? Use o programa desenvolvido em 8.5 para construir os vetores $h^{j}$ automaticamente.

**8.7** Utilizando o *Robust LMI Parser* (`https://rolmip.github.io/`), programe novamente todas as condições desenvolvidas anteriormente, mas agora tratando um número arbitrário de vértices e considerando graus genéricos para todas as variáveis de otimização. Refaça o exercício 8.6 utilizando as novas rotinas e considerando grau dois para a matriz de Lyapunov (e para as variáveis de folga se for o caso).

**8.8** Seja a matriz de Lyapunov $P(\alpha) = \alpha_{1}P_{10} + \alpha_{2}P_{01} + \alpha_{1}\alpha_{2}P_{11} + \alpha_{1}^{2}P_{20} + \alpha_{2}^{2}P_{02}$. Forneça a expressão de $P(\alpha)$ homogeneizada para grau 3 em $\alpha$.

**8.9** Considere as restrições:
$$0 \le \alpha_{1}(k) \le 1, \quad 0 \le \alpha_{1}(k+1) \le 1, \quad -1 \le \underline{b}_{1} \le \alpha_{1}(k+1) - \alpha_{1}(k) \le \overline{b}_{1} \le 1, \quad \overline{b}_{1} > \underline{b}_{1}, \quad 0 \in [\underline{b}_{1}, \overline{b}_{1}]$$
Defina os vértices da região que define o espaço factível do par $(\alpha_{1}(k), \alpha_{1}(k+1))$ em função de $\underline{b}_{1}$ e $\overline{b}_{1}$.

**8.10** Certifique a estabilidade robusta do seguinte sistema linear discreto variante no tempo:
$$x(k+1) = \left(\alpha_{1}(k)\begin{bmatrix} 0.1 & 0.9 \\ 0 & 0.1 \end{bmatrix} + \alpha_{2}(k)\begin{bmatrix} 0.5131 & 0 \\ 1 & 0.5131 \end{bmatrix}\right)x(k), \quad \alpha(k) \in \Lambda_{N}, \; \forall k \ge 0,$$
sendo que $\alpha_{1}(k)$ e $\alpha_{2}(k)$ podem variar arbitrariamente.[cite: 291, 292]