# Estimação e Filtragem
**Prof. Luciano Frezzato**  
Escola Politécnica — Universidade de São Paulo

---

## 1. Estimação (Observadores de Estado)

Nem sempre todos os estados estão disponíveis para realimentação. Pode-se estimar os estados não medidos utilizando filtros dinâmicos, cuja representação geral é:
$$\delta[\hat{x}] = \hat{A}\hat{x} + \hat{B}u + Ly \qquad (1)$$

Considere, inicialmente, um sistema LTI sem incertezas e sem ruídos:
$$\delta[x] = Ax + Bu$$
$$y = Cx \qquad (2)$$
Suponha $\text{posto}(C) = n_{y} \le n_{x}$ (sem redundância das variáveis medidas).

### Observadores de Ordem Completa

**Objetivo:** Obter uma estimativa $\hat{x}$ dos estados $x$ utilizando o filtro dinâmico (1), determinando $\hat{A}$, $\hat{B}$ e $L$ tais que:
1. $\lim_{\tau \rightarrow \infty} \left(x(\tau) - \hat{x}(\tau)\right) = 0$.
2. A dinâmica do erro de observação $e = x - \hat{x}$ dependa apenas da condição inicial $e(0) = x(0) - \hat{x}(0)$, independendo de $u$ e $y$.

A dinâmica do erro de estimação é dada por:
$$\delta[e] = \delta[x] - \delta[\hat{x}] = (A - LC)e + (B - \hat{B})u + (A - LC - \hat{A})\hat{x}$$

Para satisfazer a segunda condição, impõe-se $\hat{A} = A - LC$ e $\hat{B} = B$, obtendo-se $\delta[e] = (A - LC)e$. Sendo $(A - LC)$ assintoticamente estável, a primeira condição é atendida.

#### Observador de Luenberger de Ordem Completa
$$\delta[\hat{x}] = A\hat{x} + Bu + L(y - C\hat{x}) \qquad (3)$$

#### Projeto do Ganho de Observação

##### Definição 1 (Detectabilidade)
O sistema LTI (2) é detectável se os modos não observáveis (quando existirem) forem estáveis.

##### Teorema 2
O sistema contínuo (2) é detectável se e somente se existirem matrizes $P = P^{\top} > 0$ e $Y$ tais que:
$$A^{\top}P + PA - YC - C^{\top}Y^{\top} < 0$$
Se a condição acima for satisfeita, o ganho do observador (3) que torna a dinâmica do erro de estimação assintoticamente estável é dado por $L = P^{-1}Y$.

---

### Observadores de Ordem Reduzida

Usualmente, uma parcela dos estados encontra-se disponível na saída medida $y$. Estimar apenas os estados não medidos pode ser vantajoso em desempenho e qualidade das estimativas. Considere a mudança de variável:
$$\chi = Tx = \begin{bmatrix} y \\ z \end{bmatrix}, \quad T = \begin{bmatrix} C \\ R \end{bmatrix}$$
em que $R$ é escolhida arbitrariamente tal que $\exists T^{-1}$ e $z = Rx$ corresponde à parte do vetor de estados a ser estimada. Aplicando a transformação de similaridade sobre (2):
$$\delta[\chi] = TAT^{-1}\chi + TBu$$
$$y = CT^{-1}\chi$$
com:
$$TAT^{-1} = \begin{bmatrix} A_{11} & A_{12} \\ A_{21} & A_{22} \end{bmatrix}, \quad TB = \begin{bmatrix} B_{1} \\ B_{2} \end{bmatrix}, \quad CT^{-1} = \begin{bmatrix} I & 0 \end{bmatrix}$$

A dinâmica das variáveis a estimar é $\dot{z} = A_{22}z + A_{21}y + B_{2}u$. Adotando a dinâmica genérica do filtro:
$$\delta[\xi] = \hat{A}\xi + \hat{B}u + Hy$$
$$\hat{z} = \hat{C}\xi + \hat{D}u + Ly$$
e escolhendo $\hat{C} = I$, $\hat{D} = 0$, $\hat{A} = A_{22} - LA_{12}$, $\hat{B} = B_{2} - LB_{1}$ e $H = A_{21} - LA_{11} + \hat{A}L$, obtém-se $\delta[e] = (A_{22} - LA_{12})e$ para $e = z - \hat{z}$.

#### Estrutura do Observador de Ordem Reduzida
$$\delta[\xi] = \hat{A}\xi + (B_{2} - LB_{1})u + (A_{21} - LA_{11} + \hat{A}L)y$$
$$\hat{z} = \xi + Ly$$
com $\hat{A} = A_{22} - LA_{12}$ e $L$ projetado tal que $\delta[e] = (A_{22} - LA_{12})e$ seja assintoticamente estável. A estimativa completa do vetor de estados é recuperada por:
$$\hat{x} = T^{-1}\begin{bmatrix} y \\ \hat{z} \end{bmatrix}$$

---

### Sistemas com Ruído

Considere um sistema sujeito a ruídos:
$$\delta[x] = Ax + B_{u}u + B_{w}w, \quad x(0) = x_{0}$$
$$y = Cx + D_{w}v$$
$$z = C_{z}x \qquad (4)$$
com $w$ e $v$ sendo ruídos brancos não correlacionados com média nula e variância unitária ($\mathcal{E}\{ww^{\top}\} = W\delta(\tau)$, $\mathcal{E}\{vv^{\top}\} = V\delta(\tau)$, $\mathcal{E}\{wv^{\top}\} = 0$, $P_{0} = \mathcal{E}\{x_{0}x_{0}^{\top}\}$).

Reescrevendo (4) na forma compacta:
$$\delta[x] = Ax + B_{u}u + \tilde{B}_{w}\tilde{w}, \quad x(0) = x_{0}$$
$$y = Cx + \tilde{D}_{w}\tilde{w}$$
$$z = C_{z}x \qquad (5)$$
com $\tilde{w}^{\top} = \begin{bmatrix} w^{\top} & v^{\top} \end{bmatrix}$, $\tilde{B}_{w} = \begin{bmatrix} B_{w} & 0 \end{bmatrix}$ e $\tilde{D}_{w} = \begin{bmatrix} 0 & D_{w} \end{bmatrix}$. Considerando o estimador:
$$\delta[\hat{x}] = A\hat{x} + B_{u}u + L(y - C\hat{x})$$
$$\hat{z} = C_{z}\hat{x}$$
a dinâmica de $x_{e} = x - \hat{x}$ é dada por:
$$\delta[x_{e}] = (A - LC)x_{e} + (\tilde{B}_{w} - L\tilde{D}_{w})\tilde{w}$$
$$e = C_{z}x_{e} \qquad (6)$$
em que $e = z - \hat{z}$ é o erro de estimação.

#### Estimador $\mathcal{H}_{2}$ de Variância Mínima
Objetivo: minimizar $J = \mathcal{E}\{e^{\top}e\} = \|H_{\tilde{w}e}\|_{2}^{2}$.

##### Teorema 3 (Estimador $\mathcal{H}_{2}$)
Considere o sistema contínuo (5) com o par $(A, C)$ detectável. Se existirem matrizes $P = P^{\top} > 0$, $X$ e $Z$ tais que o problema de otimização:
$$\min \mu$$
$$\text{sujeito a:} \quad \mu - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ P\tilde{B}_{w} - Z\tilde{D}_{w} & P \end{bmatrix} > 0$$
$$\begin{bmatrix} A^{\top}P + PA - ZC - C^{\top}Z^{\top} & * \\ C_{z} & -I \end{bmatrix} < 0$$
seja factível, então $L = P^{-1}Z$ garante erro de estimação assintoticamente estável com variância de estimação dada por $\mu$.

#### Estimador $\mathcal{H}_{\infty}$
Caso as características estatísticas dos ruídos $w$ e $v$ sejam desconhecidas (assumindo apenas $w, v \in \mathcal{L}_{2}$, i.e., energia limitada), utiliza-se um estimador com custo $\mathcal{H}_{\infty}$.

##### Teorema 4 (Estimador $\mathcal{H}_{\infty}$)
Considere o sistema contínuo (5) com o par $(A, C)$ detectável. Se existirem matrizes $P = P^{\top} > 0$ e $Z$ tais que o problema de otimização:
$$\min \gamma$$
$$\text{sujeito a:} \quad \begin{bmatrix} A^{\top}P + PA - ZC - C^{\top}Z^{\top} & * & * \\ \tilde{B}_{w}^{\top}P - \tilde{D}_{w}^{\top}Z^{\top} & -\gamma I & * \\ C_{z} & 0 & -\gamma I \end{bmatrix} < 0$$
seja factível, então $L = P^{-1}Z$ garante erro de estimação assintoticamente estável e $\|H_{\tilde{w}e}(s)\|_{\infty} \le \gamma$ para todo $\tilde{w} \in \mathcal{L}_{2}$.

#### Comentários sobre Ruídos Não Unitários / Coloridos
* Caso $w$ e $v$ não possuam variâncias $W$ e $V$ unitárias, utiliza-se a normalização $w = W^{1/2}\hat{w}$ e $v = V^{1/2}\hat{v}$, onde $\hat{w} = W^{-1/2}w$ e $\hat{v} = V^{-1/2}v$ possuem variância unitária.
* Se $w$ não for branco, modela-se um filtro formador ($A_{w}$ estável) com entrada $w_{e}$ (branco, cov. unitária) e saída $w = C_{w}x_{w}$, incorporando-o ao estado aumentado $x_{a}^{\top} = \begin{bmatrix} x^{\top} & x_{w}^{\top} \end{bmatrix}$ com saída $y = \begin{bmatrix} C & 0 \end{bmatrix}x_{a} + v$.
* Se $v$ não for branco, modela-se $\delta[v] = A_{v}v + V^{1/2}v_{e}$, incorporando-o ao estado aumentado $x_{a}^{\top} = \begin{bmatrix} x^{\top} & v^{\top} \end{bmatrix}$ com entrada $\begin{bmatrix} w^{\top} & v_{e}^{\top} \end{bmatrix}^{\top}$ e saída $y_{1} = \delta[y] - A_{v}y$.

---

## 2. Filtragem de Sistemas Dinâmicos

Considere o sistema linear invariante no tempo:
$$\delta[x] = Ax + Bw$$
$$y = C_{y}x + D_{y}w$$
$$z = C_{z}x + D_{z}w \qquad (7)$$
em que $x \in \mathbb{R}^{n_{x}}$ é o estado, $w \in \mathbb{R}^{n_{w}}$ é o ruído, $y \in \mathbb{R}^{n_{y}}$ é a saída medida e $z \in \mathbb{R}^{n_{z}}$ é a saída de desempenho.

**Problema:** Determinar um filtro de ordem completa ($n_{f} = n_{x}$), linear e invariante no tempo:
$$\delta[x_{f}] = A_{f}x_{f} + B_{f}y$$
$$z_{f} = C_{f}x_{f} + D_{f}y$$
que seja assintoticamente estável e minimize a norma $\mathcal{H}_{2}$ ou $\mathcal{H}_{\infty}$ da entrada $w$ para o erro $e = z - z_{f}$.

Definindo $x_{a}^{\top} = \begin{bmatrix} x^{\top} & x_{f}^{\top} \end{bmatrix}$, o sistema aumentado é escrito como:
$$\delta[x_{a}] = A_{a}x_{a} + B_{a}w$$
$$e = C_{a}x_{a} + D_{a}w \qquad (8)$$
com:
$$A_{a} = \begin{bmatrix} A & 0 \\ B_{f}C_{y} & A_{f} \end{bmatrix}, \quad B_{a} = \begin{bmatrix} B \\ B_{f}D_{y} \end{bmatrix}, \quad C_{a} = \begin{bmatrix} C_{z} - D_{f}C_{y} & -C_{f} \end{bmatrix}, \quad D_{a} = D_{z} - D_{f}D_{y}$$

---

### Filtro $\mathcal{H}_{2}$ – Estabilidade Quadrática (Transformação Linearizante)

#### Partições da Matriz de Lyapunov
Particionando $P \in \mathbb{R}^{2n_{x} \times 2n_{x}}$ e sua inversa em blocos $n_{x} \times n_{x}$:
$$P = \begin{bmatrix} X & U^{\top} \\ U & \tilde{X} \end{bmatrix}, \quad P^{-1} = \begin{bmatrix} Y & V^{\top} \\ V & \tilde{Y} \end{bmatrix}$$
com $XY + U^{\top}V = I$, $XV^{\top} + U^{\top}\tilde{Y} = 0$, $UV^{\top} + \tilde{X}\tilde{Y} = I$ e $UY + \tilde{X}V = 0$. Definindo as matrizes não singulares:
$$S = \begin{bmatrix} Y & I \\ V & 0 \end{bmatrix}, \quad R = \begin{bmatrix} Y & 0 \\ 0 & I \end{bmatrix}, \quad Z = Y^{-1}$$
tem-se:
$$R^{-1}S^{\top}PSR^{-1} = \begin{bmatrix} Y^{-1} & Y^{-1} \\ Y^{-1} & X \end{bmatrix} = \begin{bmatrix} Z & Z \\ Z & X \end{bmatrix}$$
e as mudanças de variáveis linearizantes:
$$G = U^{\top}A_{f}VZ, \quad L = U^{\top}B_{f}, \quad F = C_{f}VZ$$

#### Lema 5 (Filtro $\mathcal{H}_{2}$ – Caso Contínuo Primal)
Assumindo $D_{z} = 0$ e $D_{f} = 0$, existe um filtro de ordem completa que resolve o problema $\mathcal{H}_{2}$ com custo garantido $\mu$ se e somente se existirem matrizes $M$, $Z = Z^{\top}$, $X = X^{\top}$, $F$, $L$ e $G$ tais que:
$$\mu^{2} \ge \text{Tr}(M)$$
$$\begin{bmatrix} M & B^{\top}Z & B^{\top}X + D_{y}^{\top}L^{\top} \\ ZB & Z & Z \\ XB + LD_{y} & Z & X \end{bmatrix} > 0$$
$$\begin{bmatrix} A^{\top}Z + ZA & A^{\top}X + ZA + C_{y}^{\top}L^{\top} + G^{\top} & C_{z}^{\top} - F^{\top} \\ XA + A^{\top}Z + LC_{y} + G & A^{\top}X + XA + LC_{y} + C_{y}^{\top}L^{\top} & C_{z}^{\top} \\ C_{z} - F & C_{z} & -I \end{bmatrix} < 0$$
Sendo o problema factível, as matrizes do filtro são dadas por:
$$A_{f} = (U^{\top})^{-1}G(VZ)^{-1}, \quad B_{f} = (U^{\top})^{-1}L, \quad C_{f} = F(VZ)^{-1}$$

#### Lema 6 (Filtro $\mathcal{H}_{2}$ – Caso Contínuo Dual)
Existe um filtro de ordem completa que resolve o problema $\mathcal{H}_{2}$ com custo garantido $\mu$ se e somente se existirem matrizes $M$, $Z = Z^{\top}$, $X = X^{\top}$, $F$, $L$ e $G$ tais que:
$$\mu^{2} \ge \text{Tr}(M)$$
$$\begin{bmatrix} M & C_{z} - F & C_{z} \\ C_{z}^{\top} - F^{\top} & Z & Z \\ C_{z}^{\top} & Z & X \end{bmatrix} > 0$$
$$\begin{bmatrix} A^{\top}Z + ZA & A^{\top}X + ZA + C_{y}^{\top}L^{\top} + G^{\top} & ZB \\ XA + A^{\top}Z + LC_{y} + G & A^{\top}X + XA + LC_{y} + C_{y}^{\top}L^{\top} & XB + LD_{y} \\ B^{\top}Z & B^{\top}X + D_{y}^{\top}L^{\top} & -I \end{bmatrix} < 0$$
Sendo o problema factível, as matrizes do filtro são dadas por:
$$A_{f} = (U^{\top})^{-1}G(VZ)^{-1}, \quad B_{f} = (U^{\top})^{-1}L, \quad C_{f} = F(VZ)^{-1}$$

#### Lema 7 (Filtro $\mathcal{H}_{2}$ – Caso Discreto Primal)
Assumindo $D_{z} = 0$ e $D_{f} = 0$, existe um filtro de ordem completa que resolve o problema $\mathcal{H}_{2}$ com custo garantido $\mu$ se e somente se existirem matrizes $M$, $Z = Z^{\top}$, $X = X^{\top}$, $F$, $L$ e $G$ tais que:
$$\mu^{2} \ge \text{Tr}(M)$$
$$\begin{bmatrix} M & * & * \\ ZB & Z & * \\ XB + LD_{y} & Z & X \end{bmatrix} > 0$$
$$\begin{bmatrix} -Z & * & * & * & * \\ -Z & -X & * & * & * \\ ZA & ZA & -Z & * & * \\ XA + LC_{y} + G & XA + LC_{y} & -Z & -X & * \\ C_{z} - F & C_{z} & 0 & 0 & -I \end{bmatrix} < 0$$
Sendo o problema factível, as matrizes do filtro são dadas por:
$$A_{f} = (U^{\top})^{-1}G(VZ)^{-1}, \quad B_{f} = (U^{\top})^{-1}L, \quad C_{f} = F(VZ)^{-1}$$

#### Lema 8 (Filtro $\mathcal{H}_{2}$ – Caso Discreto Dual)
Existe um filtro de ordem completa que resolve o problema $\mathcal{H}_{2}$ com custo garantido $\mu$ se e somente se existirem matrizes $M$, $Z = Z^{\top}$, $X = X^{\top}$, $F$, $L$ e $G$ tais que:
$$\mu^{2} \ge \text{Tr}(M)$$
$$\begin{bmatrix} M & * & * \\ C_{z}^{\top} - F^{\top} & Z & * \\ C_{z}^{\top} & Z & X \end{bmatrix} > 0$$
$$\begin{bmatrix} -Z & * & * & * & * \\ -Z & -X & * & * & * \\ ZA & ZA & -Z & * & * \\ XA + LC_{y} + G & XA + LC_{y} & -Z & -X & * \\ B^{\top}Z & B^{\top}X + D_{y}^{\top}L^{\top} & 0 & 0 & -I \end{bmatrix} < 0$$
Sendo o problema factível, as matrizes do filtro são dadas por:
$$A_{f} = (U^{\top})^{-1}G(VZ)^{-1}, \quad B_{f} = (U^{\top})^{-1}L, \quad C_{f} = F(VZ)^{-1}$$

#### Comentários sobre o Filtro $\mathcal{H}_{2}$
* As matrizes $U$ e $V$ não estão diretamente envolvidas na otimização; elas são obtidas a partir de $XY + U^{\top}V = I$ (como $Z > 0$ e $X - Z > 0$, existem $U$ e $V$ não singulares que satisfazem a identidade).
* Não há necessidade de impor $P > 0$ explicitamente, pois essa restrição já aparece no bloco $2 \times 2$ inferior das condições de traço.
* O problema deixa de ser convexo quando filtros de ordem reduzida são considerados ($n_{f} < n$).

---

### Filtro $\mathcal{H}_{\infty}$ – Estabilidade Quadrática

#### Lema 9 (Filtro $\mathcal{H}_{\infty}$ – Caso Contínuo)
Existe um filtro de ordem completa que resolve o problema $\mathcal{H}_{\infty}$ com custo garantido dado por $\gamma$ se e somente se existirem matrizes $Z = Z^{\top}$, $X = X^{\top}$, $F$, $L$, $G$ e $D_{f}$ tais que:
$$\begin{bmatrix} Z & * \\ Z & X \end{bmatrix} > 0$$
$$\begin{bmatrix} A^{\top}Z + ZA & * & * & * \\ A^{\top}Z + XA + LC_{y} + G & XA + A^{\top}X + LC_{y} + C_{y}^{\top}L^{\top} & * & * \\ B^{\top}Z & B^{\top}X + D_{y}^{\top}L^{\top} & -I & * \\ C_{z} - D_{f}C_{y} - F & C_{z} - D_{f}C_{y} & D_{z} - D_{f}D_{y} & -\gamma^{2}I \end{bmatrix} < 0$$
Sendo o problema factível, as matrizes do filtro são dadas por:
$$A_{f} = (U^{\top})^{-1}G(VZ)^{-1}, \quad B_{f} = (U^{\top})^{-1}L, \quad C_{f} = F(VZ)^{-1}$$

#### Lema 10 (Filtro $\mathcal{H}_{\infty}$ – Caso Discreto)
Existe um filtro de ordem completa que resolve o problema $\mathcal{H}_{\infty}$ com custo garantido dado por $\gamma$ se e somente se existirem matrizes $Z = Z^{\top}$, $X = X^{\top}$, $F$, $L$, $G$ e $D_{f}$ tais que:
$$\begin{bmatrix} -Z & * & * & * & * & * \\ -Z & -X & * & * & * & * \\ ZA & ZA & -Z & * & * & * \\ XA + LC_{y} + G & XA + LC_{y} & -Z & -X & * & * \\ 0 & 0 & B^{\top}Z & B^{\top}X + D_{y}^{\top}L^{\top} & -I & * \\ C_{z} - D_{f}C_{y} - F & C_{z} - D_{f}C_{y} & 0 & 0 & D_{z} - D_{f}D_{y} & -\gamma^{2}I \end{bmatrix} < 0$$
Sendo o problema factível, as matrizes do filtro são dadas por:
$$A_{f} = (U^{\top})^{-1}G(VZ)^{-1}, \quad B_{f} = (U^{\top})^{-1}L, \quad C_{f} = F(VZ)^{-1}$$

---

### Condições com Variáveis de Folga (Lacerda et al., 2011)

**Vantagens da introdução de variáveis de folga:**
* Dissociar a obtenção das matrizes do filtro da matriz de Lyapunov;
* Impor estrutura somente às variáveis de folga introduzidas;
* Processo de linearização mais simples e menor conservadorismo;
* Extensão imediata para filtragem robusta (assumindo dependência paramétrica da matriz de Lyapunov).

*(Notação: $\text{He}(X) = X + X^{\top}$)*

#### Lema 11 (Filtro $\mathcal{H}_{2}$ com Variáveis de Folga – Caso Contínuo)
Se existirem matrizes $W_{1} = W_{1}^{\top}$, $W_{2}$, $W_{3} = W_{3}^{\top}$, $M = M^{\top}$, $Q$, $K_{1}$, $K_{2}$, $E_{1}$, $E_{2}$, $X$, $G$, $L$, $C_{f}$ e escalares $\mu > 0$, $\lambda_{1}$ e $\lambda_{2}$ tais que:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} > \text{Tr}(M)$$
$$\begin{bmatrix} M & C_{z} & -C_{f} \\ * & W_{1} & W_{2} \\ * & * & W_{3} \end{bmatrix} > 0$$
$$\begin{bmatrix} \text{He}(K_{1}A + \lambda_{1}LC_{y}) & * & * & * & * \\ K_{2}A + \lambda_{2}LC_{y} + \lambda_{1}G^{\top} & \lambda_{2}\text{He}(G) & * & * & * \\ W_{1} + E_{1}A + LC_{y} - K_{1}^{\top} & W_{2} + G - K_{2}^{\top} & -\text{He}(E_{1}) & * & * \\ W_{2}^{\top} + E_{2}A + LC_{y} - \lambda_{1}X^{\top} & W_{3} + G - \lambda_{2}X^{\top} & -E_{2} - X^{\top} & -\text{He}(X) & * \\ QA + (K_{1}B + \lambda_{1}LD_{y})^{\top} & (K_{2}B + \lambda_{2}LD_{y})^{\top} & (E_{1}B + LD_{y})^{\top} - Q & (E_{2}B + LD_{y})^{\top} & \text{He}(QB) - I \end{bmatrix} < 0$$
então $A_{f} = X^{-1}G$, $B_{f} = X^{-1}L$ e $C_{f}$ são as matrizes do filtro que asseguram um custo garantido $\mathcal{H}_{2}$ dado por $\mu$.

#### Lema 12 (Filtro $\mathcal{H}_{2}$ com Variáveis de Folga – Caso Discreto)
Se existirem matrizes $W_{1} = W_{1}^{\top}$, $W_{2}$, $W_{3} = W_{3}^{\top}$, $M = M^{\top}$, $Q$, $K_{1}$, $K_{2}$, $E_{1}$, $E_{2}$, $X$, $G$, $L$, $C_{f}$ e escalares $\mu > 0$, $\lambda_{1}$ e $\lambda_{2}$ tais que:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} > \text{Tr}(M)$$
$$\begin{bmatrix} M & C_{z} & -C_{f} \\ * & W_{1} & W_{2} \\ * & * & W_{3} \end{bmatrix} > 0$$
$$\begin{bmatrix} \text{He}(K_{1}A + \lambda_{1}LC_{y}) - W_{1} & * & * & * & * \\ K_{2}A + \lambda_{2}LC_{y} + \lambda_{1}G^{\top} - W_{2}^{\top} & \lambda_{2}\text{He}(G) - W_{3} & * & * & * \\ E_{1}A + LC_{y} - K_{1}^{\top} & G - K_{2}^{\top} & W_{1} - \text{He}(E_{1}) & * & * \\ E_{2}A + LC_{y} - \lambda_{1}X^{\top} & G - \lambda_{2}X^{\top} & W_{2}^{\top} - E_{2} - X^{\top} & W_{3} - \text{He}(X) & * \\ QA + (K_{1}B + \lambda_{1}LD_{y})^{\top} & (K_{2}B + \lambda_{2}LD_{y})^{\top} & (E_{1}B + LD_{y})^{\top} - Q & (E_{2}B + LD_{y})^{\top} & \text{He}(QB) - I \end{bmatrix} < 0$$
então $A_{f} = X^{-1}G$, $B_{f} = X^{-1}L$ e $C_{f}$ são as matrizes do filtro que asseguram um custo garantido $\mathcal{H}_{2}$ dado por $\mu$.

#### Lema 13 (Filtro $\mathcal{H}_{\infty}$ com Variáveis de Folga – Caso Contínuo)
Se existirem matrizes $W_{1} = W_{1}^{\top}$, $W_{2}$, $W_{3} = W_{3}^{\top}$, $Q$, $K_{1}$, $K_{2}$, $E_{1}$, $E_{2}$, $F$, $X$, $G$, $L$, $C_{f}$, $D_{f}$ e escalares $\gamma > 0$, $\lambda_{1}$ e $\lambda_{2}$ tais que:
$$\min \gamma^{2}$$
$$\text{sujeito a:} \quad \begin{bmatrix} W_{1} & W_{2} \\ * & W_{3} \end{bmatrix} > 0$$
$$\begin{bmatrix} \text{He}(K_{1}A + \lambda_{1}LC_{y}) & * & * & * & * & * \\ K_{2}A + \lambda_{2}LC_{y} + \lambda_{1}G^{\top} & \lambda_{2}\text{He}(G) & * & * & * & * \\ W_{1} + E_{1}A + LC_{y} - K_{1}^{\top} & W_{2} + G - K_{2}^{\top} & -\text{He}(E_{1}) & * & * & * \\ W_{2}^{\top} + E_{2}A + LC_{y} - \lambda_{1}X^{\top} & W_{3} + G - \lambda_{2}X^{\top} & -E_{2} - X^{\top} & -\text{He}(X) & * & * \\ QA + (K_{1}B + \lambda_{1}LD_{y})^{\top} & (K_{2}B + \lambda_{2}LD_{y})^{\top} & (E_{1}B + LD_{y})^{\top} - Q & (E_{2}B + LD_{y})^{\top} & \text{He}(QB) - I & * \\ FA + C_{z} - D_{f}C_{y} & -C_{f} & -F & 0 & FB + D_{z} - D_{f}D_{y} & -\gamma^{2}I \end{bmatrix} < 0$$
então $A_{f} = X^{-1}G$, $B_{f} = X^{-1}L$, $C_{f}$ e $D_{f}$ são as matrizes do filtro que asseguram um custo garantido $\mathcal{H}_{\infty}$ dado por $\gamma$.

#### Lema 14 (Filtro $\mathcal{H}_{\infty}$ com Variáveis de Folga – Caso Discreto)
Se existirem matrizes $W_{1} = W_{1}^{\top}$, $W_{2}$, $W_{3} = W_{3}^{\top}$, $Q$, $K_{1}$, $K_{2}$, $E_{1}$, $E_{2}$, $F$, $X$, $G$, $L$, $C_{f}$, $D_{f}$ e escalares $\gamma > 0$, $\lambda_{1}$ e $\lambda_{2}$ tais que:
$$\min \gamma^{2}$$
$$\text{sujeito a:} \quad \begin{bmatrix} W_{1} & W_{2} \\ * & W_{3} \end{bmatrix} > 0$$
$$\begin{bmatrix} \text{He}(K_{1}A + \lambda_{1}LC_{y}) - W_{1} & * & * & * & * & * \\ K_{2}A + \lambda_{2}LC_{y} + \lambda_{1}G^{\top} - W_{2}^{\top} & \lambda_{2}\text{He}(G) - W_{3} & * & * & * & * \\ E_{1}A + LC_{y} - K_{1}^{\top} & G - K_{2}^{\top} & W_{1} - \text{He}(E_{1}) & * & * & * \\ E_{2}A + LC_{y} - \lambda_{1}X^{\top} & G - \lambda_{2}X^{\top} & W_{2}^{\top} - E_{2} - X^{\top} & W_{3} - \text{He}(X) & * & * \\ QA + (K_{1}B + \lambda_{1}LD_{y})^{\top} & (K_{2}B + \lambda_{2}LD_{y})^{\top} & (E_{1}B + LD_{y})^{\top} - Q & (E_{2}B + LD_{y})^{\top} & \text{He}(QB) - I & * \\ FA + C_{z} - D_{f}C_{y} & -C_{f} & -F & 0 & FB + D_{z} - D_{f}D_{y} & -\gamma^{2}I \end{bmatrix} < 0$$
então $A_{f} = X^{-1}G$, $B_{f} = X^{-1}L$, $C_{f}$ e $D_{f}$ são as matrizes do filtro que asseguram um custo garantido $\mathcal{H}_{\infty}$ dado por $\gamma$.

---

### Comentários Finais e Filtragem Robusta

* As condições dos Lemas 11 a 14 baseiam-se em partições apropriadas das matrizes $P$ e $W$ e das matrizes de folga $K$ e $E$ introduzidas pelo Lema de Finsler.
* Há a introdução de dois escalares $\lambda_{1}$ e $\lambda_{2}$, para os quais é necessário efetuar buscas escalares a fim de determinar o melhor conjunto que satisfaz o problema (diferentes realizações $(A_{f}, B_{f}, C_{f}, D_{f})$ podem ser obtidas conforme os valores escolhidos).
* **Filtragem robusta:** As condições dos Lemas 11 a 14 podem ser imediatamente adaptadas para sistemas incertos, arbitrando-se que todas as matrizes dependem polinomialmente dos parâmetros incertos, exceto aquelas envolvidas na recuperação das matrizes do filtro ($X$, $G$, $L$, $C_{f}$ e $D_{f}$) [cite: 145, 146, 147, 148, 149, 150, 151, 152, 153, 154, 155, 156, 157, 158, 159, 160, 161, 162, 163, 164, 165, 166, 167, 168, 169, 170, 171, 172, 173, 174, 175, 176, 177, 178, 179, 180, 181, 182, 183, 184, 185, 186, 187, 188, 189, 190, 191, 192].