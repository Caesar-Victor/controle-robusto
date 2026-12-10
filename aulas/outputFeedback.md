# Realimentação de Saída
**Prof. Luciano Frezzato**  
Escola Politécnica — Universidade de São Paulo

---

## 1. Realimentação Estática de Saída

Considere o sistema linear:
$$\delta[x] = Ax + Bu$$
$$y = Cx \qquad (1)$$
com $x \in \mathbb{R}^{n_{x}}$, $u \in \mathbb{R}^{n_{u}}$ e $y \in \mathbb{R}^{n_{y}}$.

**Problema:** Determinar um ganho de realimentação $L \in \mathbb{R}^{n_{u} \times n_{y}}$ tal que a lei de controle $u = Ly$ estabilize assintoticamente o sistema em malha fechada:
$$\delta[x] = (A + BLC)x \qquad (2)$$

* **Caso contínuo:** O sistema (2) é assintoticamente estável se e somente se existir $P > 0$ tal que:
  $$(A + BLC)^{\top}P + P(A + BLC) = A^{\top}P + PA + C^{\top}L^{\top}B^{\top}P + PBLC < 0$$
  ou $P^{-1} > 0$ tal que:
  $$P^{-1}A^{\top} + AP^{-1} + P^{-1}C^{\top}L^{\top}B^{\top} + BLCP^{-1} < 0$$
* **Caso discreto:** $(A + BLC)$ é estável se e somente se existir $P > 0$ tal que:
  $$\begin{bmatrix} -P & A^{\top}P + C^{\top}L^{\top}B^{\top}P \\ PA + PBLC & -P \end{bmatrix} < 0$$
  ou $P^{-1} > 0$ tal que:
  $$\begin{bmatrix} -P^{-1} & P^{-1}A^{\top} + P^{-1}C^{\top}L^{\top}B^{\top} \\ AP^{-1} + BLCP^{-1} & -P^{-1} \end{bmatrix} < 0$$

> **Dificuldade:** Os termos não lineares $PBLC$ e $BLCP^{-1}$ são de difícil manipulação direta.

---

### Solução via Restrição Estrutural

#### Lema 1 (Caso Contínuo)
Existe $L$ tal que o sistema contínuo (2) é estável se e somente se existirem $R \in \mathbb{R}^{(n_{x}-n_{y}) \times n_{x}}$, $W \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$T = \begin{bmatrix} C \\ R \end{bmatrix} \in \mathbb{R}^{n_{x} \times n_{x}}, \quad \text{posto}(T) = n_{x}$$
$$W > 0, \quad AW + WA^{\top} + BZ + Z^{\top}B^{\top} < 0 \qquad (3)$$
$$CWR^{\top} = 0, \quad ZR^{\top} = 0$$
Caso as condições sejam verificadas, $K = ZW^{-1} = ZC^{\top}(CWC^{\top})^{-1}C$ e $L = ZC^{\top}(CWC^{\top})^{-1}$ é o ganho estabilizante de realimentação de saída.

* **Prova:** ($\Leftarrow$) Se (3) é verificada e existe $T^{-1}$, então $K = ZW^{-1} = ZT^{\top}(TWT^{\top})^{-1}T$. Impondo $CWR^{\top} = 0$ e $ZR^{\top} = 0$:
  $$K = \begin{bmatrix} ZC^{\top} & 0 \end{bmatrix} \begin{bmatrix} CWC^{\top} & 0 \\ 0 & RWR^{\top} \end{bmatrix}^{-1} \begin{bmatrix} C \\ R \end{bmatrix} = ZC^{\top}(CWC^{\top})^{-1}C$$
  ($\Rightarrow$) Se existe $L$ tal que $(A + BLC)$ é estável, existe $W > 0$ tal que $WA^{\top} + AW + WC^{\top}L^{\top}B^{\top} + BLCW < 0$. Logo, $Z = LCW$ verifica (3) e $R^{\top} = W^{-1}C^{\perp}$ verifica as demais hipóteses.

#### Comentários
* Condições similares podem ser obtidas para o caso discreto seguindo a mesma lógica.
* Se $C = \begin{bmatrix} I_{n_{y}} & 0_{n_{y} \times (n_{x}-n_{y})} \end{bmatrix}$ e $R = \begin{bmatrix} 0_{(n_{x}-n_{y}) \times n_{y}} & I_{(n_{x}-n_{y})} \end{bmatrix}$, então $CWR^{\top} = 0$ e $ZR^{\top} = 0$ correspondem a restrições estruturais $W_{12} = 0$ e $Z_{2} = 0$.
* Impor estrutura à matriz de Lyapunov pode levar a resultados conservadores; uma solução é introduzir **variáveis de folga** e impor as restrições estruturais sobre elas.
* Qualquer escolha de $R$ tal que $\exists T^{-1}$ define uma transformação de similaridade $\overline{x} = Tx$ que leva a matriz de saída à forma $\overline{C} = CT^{-1} = \begin{bmatrix} I & 0 \end{bmatrix}$, com $\overline{A} = TAT^{-1}$ e $\overline{B} = TB$.

---

### Condições com Variáveis de Folga

#### Lema 2 (Caso Contínuo)
Se existirem uma matriz $W = W^{\top} > 0$, matrizes estruturadas:
$$G = \begin{bmatrix} G_{11} & 0 \\ G_{21} & G_{22} \end{bmatrix}, \quad Z = \begin{bmatrix} Z_{1} & 0 \end{bmatrix}$$
e um escalar $\mu > 0$ tais que:
$$\begin{bmatrix} \overline{A}G + G^{\top}\overline{A}^{\top} + \overline{B}Z + Z^{\top}\overline{B}^{\top} & * \\ W - G + \mu(\overline{A}G + \overline{B}Z)^{\top} & -\mu(G + G^{\top}) \end{bmatrix} < 0$$
seja satisfeita, então $\overline{K} = ZG^{-1} = \begin{bmatrix} Z_{1}G_{11}^{-1} & 0 \end{bmatrix}$ e $L = Z_{1}G_{11}^{-1}$ é um ganho estabilizante de realimentação estática de saída.

#### Lema 3 (Caso Discreto)
Se existirem uma matriz $W = W^{\top} > 0$, matrizes estruturadas:
$$G = \begin{bmatrix} G_{11} & 0 \\ G_{21} & G_{22} \end{bmatrix}, \quad Z = \begin{bmatrix} Z_{1} & 0 \end{bmatrix}$$
e um escalar $\mu \in (-1, 1)$ tais que:
$$\begin{bmatrix} \mu(\overline{A}G + G^{\top}\overline{A}^{\top} + \overline{B}Z + Z^{\top}\overline{B}^{\top}) - W & * \\ G^{\top}\overline{A}^{\top} + Z^{\top}\overline{B}^{\top} - \mu G & W - G - G^{\top} \end{bmatrix} < 0$$
seja satisfeita, então $\overline{K} = ZG^{-1} = \begin{bmatrix} Z_{1}G_{11}^{-1} & 0 \end{bmatrix}$ e $L = Z_{1}G_{11}^{-1}$ é um ganho estabilizante de realimentação estática de saída.

---

### O Método de Dois Estágios (Agulhari et al., 2010a, 2010b)

Determina-se um ganho virtual de realimentação de estados $K$ (ou $K(\alpha)$) no **primeiro estágio** e, no **segundo estágio**, utiliza-se $K$ para determinar o ganho $L$ de realimentação de saída.

#### Lema 4 (Caso Contínuo)
Seja $K$ um ganho de realimentação de estados tal que $A + BK$ é assintoticamente estável. Se existirem matrizes $P = P^{\top} > 0$, $F$, $G$, $H$ e $J$ tais que:
$$\begin{bmatrix} A^{\top}F^{\top} + FA + K^{\top}B^{\top}F^{\top} + FBK & * & * \\ P - F^{\top} + GA + GBK & -G - G^{\top} & * \\ B^{\top}F^{\top} + JC - HK & B^{\top}G^{\top} & -H - H^{\top} \end{bmatrix} < 0 \qquad (4)$$
então o ganho estabilizante de realimentação estática de saída é dado por $L = H^{-1}J$.

* **Prova:** Multiplica-se (4) à esquerda por $T = \begin{bmatrix} I & 0 & S^{\top} \\ 0 & I & 0 \end{bmatrix}$ com $S = H^{-1}JC - K$ e à direita por $T^{\top}$, obtendo a condição do Lema de Finsler para $A + BLC$ com $L = H^{-1}J$. Fazendo $S = 0$, recupera-se o certificado para $A + BK$.

#### Lema 5 (Caso Discreto)
Seja $K$ um ganho de realimentação de estados tal que $A + BK$ é assintoticamente estável. Se existirem matrizes $P = P^{\top} > 0$, $F$, $G$, $H$ e $J$ tais que:
$$\begin{bmatrix} A^{\top}F^{\top} + FA + K^{\top}B^{\top}F^{\top} + FBK - P & * & * \\ GA + GBK - F^{\top} & P - G - G^{\top} & * \\ B^{\top}F^{\top} + JC - HK & B^{\top}G^{\top} & -H - H^{\top} \end{bmatrix} < 0$$
então o ganho estabilizante de realimentação estática de saída é dado por $L = H^{-1}J$.

#### Comentários
* As condições são **apenas suficientes**. Caso não exista solução para um certo ganho $K$, pode-se buscar outro ganho estabilizante no primeiro estágio.
* Podem ser estendidas para sistemas incertos politópicos, **inclusive considerando incerteza na matriz de saída $C$** (o que não é possível nos Lemas 1, 2 e 3), utilizando $K(\alpha) = Z(\alpha)X(\alpha)^{-1}$ e funções de Lyapunov dependentes de parâmetros.

---

### Extensões para Custo Garantido (Realimentação Estática)

Considere o sistema:
$$\delta[x] = Ax + B_{u}u + B_{w}w$$
$$z = C_{z}x + D_{zu}u + D_{zw}w$$
$$y = C_{y}x + D_{y}w \qquad (5)$$
e a lei de controle $u = Ly$, resultando no sistema em malha fechada:
$$\delta[x] = (A + B_{u}LC_{y})x + (B_{w} + B_{u}LD_{y})w$$
$$z = (C_{z} + D_{zu}LC_{y})x + (D_{zw} + D_{zu}LD_{y})w \qquad (6)$$

#### Lema 6 (Custo Garantido $\mathcal{H}_{\infty}$)
Seja $K$ um ganho estabilizante de realimentação de estados. Se existirem matrizes $P = P^{\top} > 0$, $F$, $G$, $H$, $J$ e $V$ e um escalar $\gamma > 0$ tais que:
$$\mathcal{Q} + \begin{bmatrix} FA + A^{\top}F^{\top} + FB_{u}K + K^{\top}B_{u}^{\top}F^{\top} & * & * & * & * \\ GA + GB_{u}K - F^{\top} & -G - G^{\top} & * & * & * \\ B_{w}^{\top}F^{\top} & B_{w}^{\top}G^{\top} & 0 & * & * \\ V^{\top}(C_{z} + D_{zu}K) & 0 & V^{\top}D_{zw} & -V - V^{\top} & * \\ B_{u}^{\top}F^{\top} + JC_{y} - HK & B_{u}^{\top}G^{\top} & JD_{y} & D_{zu}^{\top}V & -H - H^{\top} \end{bmatrix} < 0$$
com:
* **Sistemas contínuos:** $\mathcal{Q} = \text{diag}(0, 0, -\gamma^{2}I, I, 0)$ (com blocos $(1,2)$ e $(2,1)$ iguais a $P$)
* **Sistemas discretos:** $\mathcal{Q} = \text{diag}(-P, P, -\gamma^{2}I, I, 0)$

forem factíveis, então $L = H^{-1}J$ estabiliza o sistema (6) com custo garantido $\mathcal{H}_{\infty}$ limitado por $\gamma$.

#### Lema 7 (Custo Garantido $\mathcal{H}_{2}$)
Assumindo $D_{zw} = 0$ e $D_{y} = 0$, seja $K$ um ganho estabilizante de realimentação de estados. Se existirem matrizes $P = P^{\top} > 0$, $M = M^{\top} > 0$, $F$, $G$, $H$, $J$ e $V$ e um escalar $\mu > 0$ tais que:
$$\mu^{2} > \text{Tr}(M)$$
$$\begin{bmatrix} M & * \\ PB_{w} & P \end{bmatrix} > 0$$
$$\mathcal{Q} + \begin{bmatrix} FA + A^{\top}F^{\top} + FB_{u}K + K^{\top}B_{u}^{\top}F^{\top} & * & * & * \\ GA + GB_{u}K - F^{\top} & -G - G^{\top} & * & * \\ V^{\top}(C_{z} + D_{zu}K) & 0 & -V - V^{\top} & * \\ B_{u}^{\top}F^{\top} + JC_{y} - HK & B_{u}^{\top}G^{\top} & D_{zu}^{\top}V & -H - H^{\top} \end{bmatrix} < 0$$
com:
* **Sistemas contínuos:** $\mathcal{Q} = \begin{bmatrix} 0 & P & 0 & 0 \\ P & 0 & 0 & 0 \\ 0 & 0 & I & 0 \\ 0 & 0 & 0 & 0 \end{bmatrix}$
* **Sistemas discretos:** $\mathcal{Q} = \begin{bmatrix} -P & 0 & 0 & 0 \\ 0 & P & 0 & 0 \\ 0 & 0 & I & 0 \\ 0 & 0 & 0 & 0 \end{bmatrix}$

forem factíveis, então $L = H^{-1}J$ estabiliza o sistema (6) com custo garantido $\mathcal{H}_{2}$ limitado por $\mu$.

---

## 2. Realimentação Dinâmica de Saída

A realimentação dinâmica projeta um controlador com dinâmica própria:
$$\delta[x_{c}] = A_{c}x_{c} + B_{c}y$$
$$u = C_{c}x_{c} + D_{c}y \qquad (7)$$
com $x_{c} \in \mathbb{R}^{n_{c}}$ (via de regra, adota-se ordem completa $n_{c} = n_{x}$ para garantir convexidade).

Tomando o sistema (5) e o controlador (7), o sistema aumentado em malha fechada é descrito por:
$$\begin{bmatrix} \delta[x] \\ \delta[x_{c}] \end{bmatrix} = \underbrace{\begin{bmatrix} A + B_{u}D_{c}C_{y} & B_{u}C_{c} \\ B_{c}C_{y} & A_{c} \end{bmatrix}}_{A_{cl}} \begin{bmatrix} x \\ x_{c} \end{bmatrix} + \underbrace{\begin{bmatrix} B_{w} + B_{u}D_{c}D_{y} \\ B_{c}D_{y} \end{bmatrix}}_{B_{cl}} w$$
$$z = \underbrace{\begin{bmatrix} C_{z} + D_{zu}D_{c}C_{y} & D_{zu}C_{c} \end{bmatrix}}_{C_{cl}} \begin{bmatrix} x \\ x_{c} \end{bmatrix} + \underbrace{\left[ D_{zw} + D_{zu}D_{c}D_{y} \right]}_{D_{cl}} w \qquad (8)$$

---

### Controle $\mathcal{H}_{2}$ e $\mathcal{H}_{\infty}$ – Sistemas Contínuos

#### Transformação Linearizante (Caso Contínuo)
Particionando $W$ e $W^{-1}$ e definindo $T$:
$$W = \begin{bmatrix} X & U^{\top} \\ U & \hat{X} \end{bmatrix}, \quad W^{-1} = \begin{bmatrix} Y & V \\ V^{\top} & \hat{Y} \end{bmatrix}, \quad T = \begin{bmatrix} I & Y \\ 0 & V^{\top} \end{bmatrix}$$
e aplicando a mudança de variáveis (11):
$$R = D_{c}, \quad L = C_{c}U + D_{c}C_{y}X, \quad F = VB_{c} + YB_{u}D_{c}$$
$$Q = VA_{c}U + YAX + VB_{c}C_{y}X + YB_{u}C_{c}U + YB_{u}D_{c}C_{y}X$$
Para $n_{c} = n_{x}$ (com $U, V$ não singulares satisfazendo $YX + VU = I$), recuperam-se as matrizes do controlador por (12):
$$\begin{bmatrix} A_{c} & B_{c} \\ C_{c} & D_{c} \end{bmatrix} = \begin{bmatrix} V^{-1} & -V^{-1}YB_{u} \\ 0 & I \end{bmatrix} \begin{bmatrix} Q - YAX & F \\ L & R \end{bmatrix} \begin{bmatrix} U^{-1} & 0 \\ -C_{y}XU^{-1} & I \end{bmatrix} \qquad (12)$$

#### Teorema 9 (Controle $\mathcal{H}_{2}$ Primal – Sistemas Contínuos)
Assumindo $D_{zw} = 0$ e $D_{y} = 0$, o sistema (8) com controlador de ordem completa ($n_{c} = n_{x}$) é assintoticamente estável com norma $\mathcal{H}_{2}$ dada por $\mu$ se e somente se existirem matrizes $X = X^{\top}$, $Y = Y^{\top}$, $M = M^{\top}$, $Q$, $F$, $L$ e $R$ tais que:
$$\mu^{2} > \text{Tr}(M)$$
$$\begin{bmatrix} M & * & * \\ XC_{z}^{\top} + L^{\top}D_{zu}^{\top} & X & * \\ C_{z}^{\top} + C_{y}^{\top}R^{\top}D_{zu}^{\top} & I & Y \end{bmatrix} > 0$$
$$\begin{bmatrix} AX + XA^{\top} + B_{u}L + L^{\top}B_{u}^{\top} & * & * \\ A^{\top} + C_{y}^{\top}R^{\top}B_{u}^{\top} + Q & A^{\top}Y + YA + FC_{y} + C_{y}^{\top}F^{\top} & * \\ B_{w}^{\top} & B_{w}^{\top}Y & -I \end{bmatrix} < 0$$
As matrizes do controlador são obtidas como em (12) com $YX + VU = I$.

#### Teorema 10 (Controle $\mathcal{H}_{2}$ Dual – Sistemas Contínuos)
Considere um controlador de ordem completa ($n_{c} = n_{x}$). O sistema (8) é assintoticamente estável com norma $\mathcal{H}_{2}$ dada por $\mu$ se e somente se existirem matrizes $X = X^{\top}$, $Y = Y^{\top}$, $M = M^{\top}$, $Q$, $F$, $L$ e $R$ tais que:
$$\mu^{2} > \text{Tr}(M)$$
$$\begin{bmatrix} M & * & * \\ B_{w} & X & * \\ YB_{w} & I & Y \end{bmatrix} > 0$$
$$\begin{bmatrix} AX + XA^{\top} + B_{u}L + L^{\top}B_{u}^{\top} & * & * \\ A^{\top} + C_{y}^{\top}R^{\top}B_{u}^{\top} + Q & A^{\top}Y + YA + FC_{y} + C_{y}^{\top}F^{\top} & * \\ C_{z}X + D_{zu}L & C_{z} + D_{zu}RC_{y} & -I \end{bmatrix} < 0$$
As matrizes do controlador são obtidas como em (12) com $YX + VU = I$.

#### Teorema 12 (Controle $\mathcal{H}_{\infty}$ – Sistemas Contínuos)
Considere um controlador de ordem completa ($n_{c} = n_{x}$). O sistema (8) é assintoticamente estável com norma $\mathcal{H}_{\infty}$ dada por $\gamma$ se e somente se existirem matrizes $X = X^{\top}$, $Y = Y^{\top}$, $Q$, $F$, $L$ e $R$ tais que:
$$\begin{bmatrix} X & I \\ I & Y \end{bmatrix} > 0$$
$$\begin{bmatrix} AX + XA^{\top} + B_{u}L + L^{\top}B_{u}^{\top} & * & * & * \\ A^{\top} + C_{y}^{\top}R^{\top}B_{u}^{\top} + Q & A^{\top}Y + YA + FC_{y} + C_{y}^{\top}F^{\top} & * & * \\ B_{w}^{\top} + D_{y}^{\top}R^{\top}B_{u}^{\top} & B_{w}^{\top}Y + D_{y}^{\top}F^{\top} & -\gamma^{2}I & * \\ C_{z}X + D_{zu}L & C_{z} + D_{zu}RC_{y} & D_{zw} + D_{zu}RD_{y} & -I \end{bmatrix} < 0$$
As matrizes do controlador são obtidas como em (12) com $YX + VU = I$.

---

### Controle $\mathcal{H}_{2}$ e $\mathcal{H}_{\infty}$ – Sistemas Discretos

Diferente do caso contínuo, utiliza-se uma variável de folga $G$ (particionada como $G = \begin{bmatrix} X & ? \\ U & ? \end{bmatrix}$, $G^{-1} = \begin{bmatrix} Y^{\top} & ? \\ V^{\top} & ? \end{bmatrix}$ e $T = \begin{bmatrix} I & Y^{\top} \\ 0 & V^{\top} \end{bmatrix}$), o que possibilita menor conservadorismo. As matrizes do controlador são recuperadas por (12) com $YX + VU = S$.

#### Teorema 14 (Controle $\mathcal{H}_{2}$ – Sistemas Discretos)
Assumindo $D_{zw} = 0$ e $D_{y} = 0$, considere um controlador de ordem completa ($n_{c} = n_{x}$). O sistema (8) é assintoticamente estável com norma $\mathcal{H}_{2}$ dada por $\mu$ se e somente se existirem matrizes $P = P^{\top}$, $H = H^{\top}$, $M = M^{\top}$, $X$, $Y$, $S$, $J$, $Q$, $F$, $L$ e $R$ tais que:
$$\mu^{2} > \text{Tr}(M)$$
$$\begin{bmatrix} M & * & * \\ XC_{z}^{\top} + L^{\top}D_{zu}^{\top} & X + X^{\top} - P & * \\ C_{z}^{\top} + C_{y}^{\top}R^{\top}D_{zu}^{\top} & I + S^{\top} - J & Y + Y^{\top} - H \end{bmatrix} > 0$$
$$\begin{bmatrix} -P & * & * & * & * \\ -J^{\top} & -H & * & * & * \\ X^{\top}A^{\top} + L^{\top}B_{u}^{\top} & Q^{\top} & P - X - X^{\top} & * & * \\ A^{\top} + C_{y}^{\top}R^{\top}B_{u}^{\top} & A^{\top}Y^{\top} + C_{y}^{\top}F^{\top} & J^{\top} - S - I & H - Y - Y^{\top} & * \\ B_{w}^{\top} & B_{w}^{\top}Y^{\top} & 0 & 0 & -I \end{bmatrix} < 0$$
As matrizes do controlador são obtidas como em (12) com $YX + VU = S$.

#### Teorema 15 (Controle $\mathcal{H}_{\infty}$ – Sistemas Discretos)
Considere um controlador de ordem completa ($n_{c} = n_{x}$). O sistema (8) é assintoticamente estável com norma $\mathcal{H}_{\infty}$ dada por $\gamma$ se e somente se existirem matrizes $P = P^{\top}$, $H = H^{\top}$, $X$, $Y$, $S$, $J$, $Q$, $F$, $L$ e $R$ tais que:
$$\begin{bmatrix} -P & * & * & * & * & * \\ -J^{\top} & -H & * & * & * & * \\ X^{\top}A^{\top} + L^{\top}B_{u}^{\top} & Q^{\top} & P - X - X^{\top} & * & * & * \\ A^{\top} + C_{y}^{\top}R^{\top}B_{u}^{\top} & A^{\top}Y^{\top} + C_{y}^{\top}F^{\top} & J^{\top} - S - I & H - Y - Y^{\top} & * & * \\ B_{w}^{\top} + D_{y}^{\top}R^{\top}B_{u}^{\top} & B_{w}^{\top}Y^{\top} + D_{y}^{\top}F^{\top} & 0 & 0 & -\gamma^{2}I & * \\ C_{z}X + D_{zu}L & C_{z} + D_{zu}RC_{y} & 0 & 0 & D_{zw} + D_{zu}RD_{y} & -I \end{bmatrix} < 0$$
As matrizes do controlador são obtidas como em (12) com $YX + VU = S$.

---

### Comentários e Alternativa para Controle Robusto

* **Ordem reduzida ($n_{c} < n_{x}$):** Requer impor a restrição adicional não convexa $\text{posto}(YX - I) = n_{c}$ (ou impor restrições estruturais às variáveis do controlador). Escolhendo $n_{c} = 0$ (controlador estático), tem-se $X = Y^{-1}$.
* **Limitação em sistemas incertos:** A formulação direta via mudança de variáveis não pode ser estendida para sistemas com incertezas invariantes no tempo, pois as matrizes do controlador recuperadas dependem das matrizes da planta (embora possa ser usada para ganho escalonado em sistemas variantes no tempo com parâmetros medidos em tempo real).
* **Alternativa para Controle Robusto:** Reescreve-se o sistema aumentado (8) colocando as matrizes do controlador em bloco único, reduzindo o problema a uma **realimentação estática de saída**:
  $$\begin{bmatrix} \delta[x] \\ \delta[x_{c}] \end{bmatrix} = \left( \begin{bmatrix} A & 0 \\ 0 & 0 \end{bmatrix} + \begin{bmatrix} 0 & B_{u} \\ I & 0 \end{bmatrix} \begin{bmatrix} A_{c} & B_{c} \\ C_{c} & D_{c} \end{bmatrix} \begin{bmatrix} 0 & I \\ C_{y} & 0 \end{bmatrix} \right) \begin{bmatrix} x \\ x_{c} \end{bmatrix} + \left( \begin{bmatrix} B_{w} \\ 0 \end{bmatrix} + \begin{bmatrix} 0 & B_{u} \\ I & 0 \end{bmatrix} \begin{bmatrix} A_{c} & B_{c} \\ C_{c} & D_{c} \end{bmatrix} \begin{bmatrix} 0 \\ D_{y} \end{bmatrix} \right) w$$
  $$z = \left( \begin{bmatrix} C_{z} & 0 \end{bmatrix} + \begin{bmatrix} 0 & D_{zu} \end{bmatrix} \begin{bmatrix} A_{c} & B_{c} \\ C_{c} & D_{c} \end{bmatrix} \begin{bmatrix} 0 & I \\ C_{y} & 0 \end{bmatrix} \right) \begin{bmatrix} x \\ x_{c} \end{bmatrix} + \left( D_{zw} + \begin{bmatrix} 0 & D_{zu} \end{bmatrix} \begin{bmatrix} A_{c} & B_{c} \\ C_{c} & D_{c} \end{bmatrix} \begin{bmatrix} 0 \\ D_{y} \end{bmatrix} \right) w$$
  * **Vantagens:** Extensão imediata para sistemas com incertezas invariantes no tempo, controle robusto, síntese direta de controladores de ordem reduzida e uso de funções de Lyapunov dependentes de parâmetros [cite: 193, 194, 195, 196, 197, 198, 199, 200, 201, 202, 203, 204, 205, 206, 207, 208, 209, 210, 211, 212, 213, 214, 215, 216, 217, 218, 219, 220, 221, 222, 223, 224, 225, 226, 227, 228, 229, 230, 231, 232, 233, 234].