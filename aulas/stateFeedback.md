# Realimentação de Estados
**Prof. Luciano Frezzato**  
Escola Politécnica — Universidade de São Paulo

---

## 1. Estabilização por Realimentação de Estados

Considere o sistema linear invariante no tempo:
$$\delta[x] = Ax + Bu, \quad x \in \mathbb{R}^{n_{x}}, \quad u \in \mathbb{R}^{n_{u}}$$

**Problema:** Deseja-se determinar um ganho de realimentação $K \in \mathbb{R}^{n_{u} \times n_{x}}$ tal que a lei de controle $u = Kx$ estabilize assintoticamente o sistema em malha fechada:
$$\delta[x] = (A + BK)x$$

* **Possíveis soluções:**
  * Alocação de polos
  * Problema de otimização envolvendo LMIs

### Estabilidade em Malha Fechada – Caso Contínuo

#### Teorema 1
O sistema em malha fechada $\dot{x} = (A + BK)x$ é assintoticamente estável se e somente se existirem $W = W^{\top} \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$W > 0$$
$$AW + WA^{\top} + BZ + Z^{\top}B^{\top} < 0$$
Caso as condições sejam factíveis, o ganho de realimentação de estados é dado por $K = ZW^{-1}$.

* **Prova:** Utilizando a função de Lyapunov $V(x) = x^{\top}Px$, com $P = P^{\top} > 0$, tem-se:
  $$(A + BK)^{\top}P + P(A + BK) < 0$$
  Aplicando uma transformação de congruência com $P^{-1}$ à esquerda e à direita, leva-se a desigualdade acima à forma:
  $$P^{-1}\left[(A + BK)^{\top}P + P(A + BK)\right]P^{-1} = P^{-1}(A + BK)^{\top} + (A + BK)P^{-1} < 0$$
  Finalmente, fazendo a mudança de variáveis $W = P^{-1}$ e $Z = KW$, obtém-se:
  $$AW + WA^{\top} + BZ + Z^{\top}B^{\top} < 0$$

### Estabilidade em Malha Fechada – Caso Discreto

#### Teorema 2
O sistema em malha fechada $x_{k+1} = (A + BK)x_{k}$ é assintoticamente estável se e somente se existirem $W = W^{\top} \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$\begin{bmatrix} -W & WA^{\top} + Z^{\top}B^{\top} \\ AW + BZ & -W \end{bmatrix} < 0 \qquad (1)$$
Caso a condição seja factível, o ganho de realimentação de estados é dado por $K = ZW^{-1}$.

* **Prova:** Utilizando a função de Lyapunov $V(x_{k}) = x_{k}^{\top}Px_{k}$, com $P = P^{\top} > 0$, tem-se:
  $$(A + BK)^{\top}P(A + BK) - P < 0$$
  que, por meio de um complemento de Schur, leva a:
  $$\begin{bmatrix} -P & A^{\top} + K^{\top}B^{\top} \\ A + BK & -P^{-1} \end{bmatrix} < 0$$
  Aplicando a transformação de congruência $T = \text{diag}(P^{-1}, I)$ à esquerda e à direita, e fazendo a mudança de variáveis $W = P^{-1}$ e $Z = KW$, obtém-se a LMI (1).

---

## 2. Lema de Finsler na Estabilização

Condições alternativas para determinação de um ganho estabilizante $K$ podem ser obtidas com a utilização de variáveis de folga introduzidas pelo Lema de Finsler, aplicado ao sistema dual ($\delta[x] = (A + BK)^{\top}x$) em malha fechada:
$$\mathcal{Q} + \begin{bmatrix} X_{1}(A+BK)^{\top} + (A+BK)X_{1}^{\top} & (A+BK)X_{2}^{\top} - X_{1} \\ X_{2}(A+BK)^{\top} - X_{1}^{\top} & -X_{2} - X_{2}^{\top} \end{bmatrix} < 0$$
em que:
* **Caso contínuo:** $\mathcal{Q} = \begin{bmatrix} 0 & W \\ W & 0 \end{bmatrix}$
* **Caso discreto:** $\mathcal{Q} = \begin{bmatrix} -W & 0 \\ 0 & W \end{bmatrix}$

Como tanto $X_{1}$ quanto $X_{2}$ multiplicam a matriz $K$, para obter uma desigualdade linear é necessário escolher $X_{1}$ e $X_{2}$ tais que as linearizações dos produtos $KX_{1}^{\top}$ e $KX_{2}^{\top}$ sejam únicas.

### Lema de Finsler – Caso Contínuo
Para sistemas contínuos, a escolha usual é $X_{1} = X^{\top}$ e $X_{2} = \xi X^{\top}$, com $\xi > 0$ escolhido arbitrariamente.

#### Teorema 3
Existe um ganho de realimentação de estados $K$ tal que $A + BK$ é estável em malha fechada se e somente se, para um escalar $\xi > 0$ dado, existirem $0 < W = W^{\top} \in \mathbb{R}^{n_{x} \times n_{x}}$, $X \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$\begin{bmatrix} AX + X^{\top}A^{\top} + BZ + Z^{\top}B^{\top} & W - X^{\top} + \xi AX + \xi BZ \\ W - X + \xi X^{\top}A^{\top} + \xi Z^{\top}B^{\top} & -\xi X - \xi X^{\top} \end{bmatrix} < 0$$
Se a condição for factível, então $K = ZX^{-1}$.

* **Prova:** Note que a matriz $X$ é invertível, pois o bloco $(2,2)$ garante $X + X^{\top} > 0$. Logo, $K = ZX^{-1}$. A condição do Teorema 3 pode ser escrita como:
  $$\begin{bmatrix} 0 & W \\ W & 0 \end{bmatrix} + \begin{bmatrix} A + BK \\ -I \end{bmatrix} X \begin{bmatrix} I & \xi I \end{bmatrix} + \begin{bmatrix} I \\ \xi I \end{bmatrix} X^{\top} \begin{bmatrix} (A + BK)^{\top} & -I \end{bmatrix} < 0$$
  Aplicando o Lema da Projeção com $\mathcal{U}^{\perp} = \begin{bmatrix} I \\ (A + BK)^{\top} \end{bmatrix}$ e $\mathcal{V}^{\perp} = \begin{bmatrix} \xi I \\ -I \end{bmatrix}$, tem-se:
  $$\mathcal{U^{\perp}}^{\top}\mathcal{Q}\mathcal{U}^{\perp} = (A + BK)W + W(A + BK)^{\top} < 0$$
  $$\mathcal{V^{\perp}}^{\top}\mathcal{Q}\mathcal{V}^{\perp} = -2\xi W < 0$$
  o que implica em $W > 0$ e $\xi > 0$.

### Lema de Finsler – Caso Discreto
Para sistemas discretos, a escolha usual é $X_{1} = \xi X^{\top}$ e $X_{2} = X^{\top}$, com $|\xi| < 1$ escolhido arbitrariamente.

#### Teorema 4
Existe um ganho de realimentação de estados $K$ tal que $A + BK$ é estável em malha fechada se e somente se, para um escalar $|\xi| < 1$ dado, existirem $0 < W = W^{\top} \in \mathbb{R}^{n_{x} \times n_{x}}$, $X \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$\begin{bmatrix} \xi AX + \xi X^{\top}A^{\top} + \xi BZ + \xi Z^{\top}B^{\top} - W & AX + BZ - \xi X^{\top} \\ X^{\top}A^{\top} + Z^{\top}B^{\top} - \xi X & W - X - X^{\top} \end{bmatrix} < 0$$
Se a condição for factível, então $K = ZX^{-1}$.

* **Prova:** Note que a matriz $X$ é invertível, pois o bloco $(2,2)$ garante $X + X^{\top} > W > 0$. Logo, $K = ZX^{-1}$. A condição do Teorema 4 pode ser escrita como:
  $$\begin{bmatrix} -W & 0 \\ 0 & W \end{bmatrix} + \begin{bmatrix} A + BK \\ -I \end{bmatrix} X \begin{bmatrix} \xi I & I \end{bmatrix} + \begin{bmatrix} \xi I \\ I \end{bmatrix} X^{\top} \begin{bmatrix} (A + BK)^{\top} & -I \end{bmatrix} < 0$$
  Aplicando o Lema da Projeção com $\mathcal{U}^{\perp} = \begin{bmatrix} I \\ (A + BK)^{\top} \end{bmatrix}$ e $\mathcal{V}^{\perp} = \begin{bmatrix} I \\ -\xi I \end{bmatrix}$, tem-se:
  $$\mathcal{U^{\perp}}^{\top}\mathcal{Q}\mathcal{U}^{\perp} = (A + BK)W(A + BK)^{\top} - W < 0$$
  $$\mathcal{V^{\perp}}^{\top}\mathcal{Q}\mathcal{V}^{\perp} = -(1 - \xi^{2})W < 0$$
  o que implica em $W > 0$ e $-1 < \xi < 1$.

### Comentários
* A busca conjunta do ganho de realimentação $K$ e da matriz de Lyapunov $P$ é transformada em um problema convexo utilizando as metodologias vistas.
* Escolhendo $\xi = 0$ e $X = X^{\top} = W$ na condição do Teorema 4, recai-se precisamente na condição (1).
* Para sistemas precisamente conhecidos, a introdução de variáveis extras às LMIs não traz vantagens significativas frente a LMIs sem variáveis de folga.

---

## 3. Controle Ótimo $\mathcal{H}_{\infty}$ (Sistemas Precisos)

Considere o sistema linear invariante no tempo:
$$\delta[x] = Ax + B_{u}u + B_{w}w$$
$$y = Cx + D_{u}u + D_{w}w \qquad (2)$$

**Problema:** Determinar um ganho estabilizante $K \in \mathbb{R}^{n_{u} \times n_{x}}$ tal que $u = Kx$ estabilize assintoticamente e minimize a norma $\mathcal{H}_{\infty}$ do sistema em malha fechada:
$$\delta[x] = (A + B_{u}K)x + B_{w}w$$
$$y = (C + D_{u}K)x + D_{w}w$$

### Caso Contínuo

#### Teorema 5
O sistema a tempo contínuo (2) é estabilizável por realimentação de estados com norma $\mathcal{H}_{\infty}$ igual a $\gamma$ se e somente se existirem $W = W^{\top} > 0$ e $Z$ tais que o problema convexo de otimização:
$$\min \gamma^{2}$$
$$\text{sujeito a:} \quad \begin{bmatrix} AW + WA^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top} & * & * \\ CW + D_{u}Z & -I & * \\ B_{w}^{\top} & D_{w}^{\top} & -\gamma^{2}I \end{bmatrix} < 0$$
seja factível. Na solução ótima, $K = ZW^{-1}$ e $\|H(s)\|_{\infty} = \gamma$.

* **Prova:** Multiplique a desigualdade à direita por $T = \text{diag}(W^{-1}, I, I)$ e à esquerda por $T^{\top}$, obtendo:
  $$\begin{bmatrix} W^{-1}A + A^{\top}W^{-1} + B_{u}ZW^{-1} + W^{-1}Z^{\top}B_{u}^{\top} & * & * \\ C + D_{u}ZW^{-1} & -I & * \\ B_{w}^{\top}W^{-1} & D_{w}^{\top} & -\gamma^{2}I \end{bmatrix} < 0$$
  Escolhendo $P = W^{-1}$ e $K = ZW^{-1}$ e aplicando um complemento de Schur em relação ao elemento $(2, 2)$, tem-se:
  $$\begin{bmatrix} P(A + B_{u}K) + (A + B_{u}K)^{\top}P + (C + D_{u}K)^{\top}(C + D_{u}K) & * \\ B_{w}^{\top}P + D_{w}^{\top}(C + D_{u}K) & D_{w}^{\top}D_{w} - \gamma^{2}I \end{bmatrix} < 0$$
  que corresponde ao *Bounded Real Lemma* (BRL) para o sistema contínuo em malha fechada.

### Caso Discreto

#### Teorema 6
O sistema a tempo discreto (2) é estabilizável por realimentação de estados com norma $\mathcal{H}_{\infty}$ igual a $\gamma$ se e somente se existirem $W = W^{\top} > 0$ e $Z$ tais que o problema convexo de otimização:
$$\min \gamma^{2}$$
$$\text{sujeito a:} \quad \begin{bmatrix} -W & * & * & * \\ AW + B_{u}Z & -W & * & * \\ 0 & B_{w}^{\top} & -\gamma^{2}I & * \\ CW + D_{u}Z & 0 & D_{w} & -I \end{bmatrix} < 0$$
seja factível. Na solução ótima, $K = ZW^{-1}$ e $\|H(z)\|_{\infty} = \gamma$.

* **Prova:** Multiplique a desigualdade à direita por $T = \text{diag}(W^{-1}, W^{-1}, I, I)$ e à esquerda por $T^{\top}$, obtendo:
  $$\begin{bmatrix} -W^{-1} & * & * & * \\ W^{-1}(A + B_{u}ZW^{-1}) & -W^{-1} & * & * \\ 0 & B_{w}^{\top}W^{-1} & -\gamma^{2}I & * \\ C + D_{u}ZW^{-1} & 0 & D_{w} & -I \end{bmatrix} < 0$$
  Escolhendo $P = W^{-1}$ e $K = ZW^{-1}$ e aplicando dois complementos de Schur em relação aos elementos $(2, 2)$ e $(4, 4)$, tem-se:
  $$\begin{bmatrix} (A + B_{u}K)^{\top}P(A + B_{u}K) - P + (C + D_{u}K)^{\top}(C + D_{u}K) & * \\ B_{w}^{\top}P(A + B_{u}K) + D_{w}^{\top}(C + D_{u}K) & B_{w}^{\top}PB_{w} + D_{w}^{\top}D_{w} - \gamma^{2}I \end{bmatrix} < 0$$
  que corresponde ao BRL para o sistema discreto em malha fechada.

### Condições Equivalentes (com Variáveis de Folga)

#### Lema 7 (Caso Contínuo)
O sistema a tempo contínuo (2) é estabilizável por realimentação de estados com norma $\mathcal{H}_{\infty}$ igual a $\gamma$ se e somente se existirem $W = W^{\top} > 0$, $X$ e $Z$ tais que o problema convexo de otimização:
$$\min \gamma^{2}$$
$$\text{sujeito a:} \quad \begin{bmatrix} AX + X^{\top}A^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top} & * & * & * \\ W - X^{\top} + \xi AX + \xi B_{u}Z & -\xi X - \xi X^{\top} & * & * \\ CX + D_{u}Z & 0 & -I & * \\ B_{w}^{\top} & \xi B_{w}^{\top} & D_{w}^{\top} & -\gamma^{2}I \end{bmatrix} < 0$$
seja factível para um escalar $\xi > 0$ arbitrário. Na solução ótima, $K = ZX^{-1}$ e $\|H(s)\|_{\infty} = \gamma$.

#### Lema 8 (Caso Discreto)
O sistema a tempo discreto (2) é estabilizável por realimentação de estados com norma $\mathcal{H}_{\infty}$ igual a $\gamma$ se e somente se existirem $W = W^{\top} > 0$, $X$ e $Z$ tais que o problema convexo de otimização:
$$\min \gamma^{2}$$
$$\text{sujeito a:} \quad \begin{bmatrix} \xi(AX + X^{\top}A^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top}) - W & * & * & * \\ AX + B_{u}Z - \xi X^{\top} & W - X - X^{\top} & * & * \\ CX + D_{u}Z & 0 & -I & * \\ 0 & B_{w}^{\top} & D_{w}^{\top} & -\gamma^{2}I \end{bmatrix} < 0$$
seja factível para um escalar $-1 < \xi < 1$ arbitrário. Na solução ótima, $K = ZX^{-1}$ e $\|H(z)\|_{\infty} = \gamma$.

---

## 4. Controle Ótimo $\mathcal{H}_{2}$ (Sistemas Precisos)

Considere o sistema linear invariante no tempo:
$$\delta[x] = Ax + B_{u}u + B_{w}w$$
$$y = Cx + D_{u}u \qquad (3)$$

**Problema:** Determinar um ganho estabilizante $K \in \mathbb{R}^{n_{u} \times n_{x}}$ tal que $u = Kx$ estabilize assintoticamente e minimize a norma $\mathcal{H}_{2}$ do sistema em malha fechada:
$$\delta[x] = (A + B_{u}K)x + B_{w}w$$
$$y = (C + D_{u}K)x$$

Pode-se utilizar ou o gramiano de controlabilidade ou o gramiano de observabilidade para computar o valor da norma $\mathcal{H}_{2}$ do sistema.

### Caso Contínuo (Primal)

#### Teorema 9
O sistema a tempo contínuo (3) é estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ igual a $\mu$ se e somente se existirem $W = W^{\top} > 0$, $X = X^{\top} > 0$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ B_{w} & W \end{bmatrix} > 0 \qquad (4)$$
$$\begin{bmatrix} AW + WA^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top} & * \\ CW + D_{u}Z & -I \end{bmatrix} < 0 \qquad (5)$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZW^{-1}$ e $\|H(s)\|_{2} = \mu$.

* **Prova:** Por meio de um complemento de Schur, (4) é equivalente a $X - B_{w}^{\top}W^{-1}B_{w} > 0$, logo $\mu^{2} > \text{Tr}(X) > \text{Tr}(B_{w}^{\top}W^{-1}B_{w}) > 0$. Multiplicando (5) à direita por $T = \text{diag}(W^{-1}, I)$ e à esquerda por $T^{\top}$, escolhendo $P = W^{-1}$ e $K = ZW^{-1}$ e aplicando um complemento de Schur, tem-se:
  $$P(A + B_{u}K) + (A + B_{u}K)^{\top}P + (C + D_{u}K)^{\top}(C + D_{u}K) < 0$$
  que corresponde ao gramiano de observabilidade em malha fechada.

### Caso Contínuo (Dual)

#### Teorema 10
O sistema a tempo contínuo (3) é estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ igual a $\mu$ se e somente se existirem $W = W^{\top} > 0$, $X = X^{\top} > 0$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ WC^{\top} + Z^{\top}D_{u}^{\top} & W \end{bmatrix} > 0 \qquad (6)$$
$$\begin{bmatrix} AW + WA^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top} & * \\ B_{w}^{\top} & -I \end{bmatrix} < 0 \qquad (7)$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZW^{-1}$ e $\|H(s)\|_{2} = \mu$.

* **Prova:** Por complemento de Schur, (6) equivale a $X - (C + D_{u}ZW^{-1})W(C + D_{u}ZW^{-1})^{\top} > 0$, logo $\mu^{2} > \text{Tr}(X) > \text{Tr}((C + D_{u}K)W(C + D_{u}K)^{\top}) > 0$. Aplicando complemento de Schur a (7) com $K = ZW^{-1}$, obtém-se:
  $$(A + B_{u}K)W + W(A + B_{u}K)^{\top} + B_{w}B_{w}^{\top} < 0$$
  que corresponde ao gramiano de controlabilidade em malha fechada.

> **Nota:** Para sistemas precisamente conhecidos, as estratégias primal e dual fornecem os mesmos resultados para o cômputo de ganho estabilizante e norma $\mathcal{H}_{2}$. Diferenças podem ocorrer nas extensões para custo garantido (sistemas incertos ou variantes no tempo).

### Caso Discreto (Primal)

#### Teorema 11
O sistema a tempo discreto (3) é estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ igual a $\mu$ se e somente se existirem $W = W^{\top} > 0$, $X = X^{\top} > 0$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ B_{w} & W \end{bmatrix} > 0 \qquad (8)$$
$$\begin{bmatrix} -W & * & * \\ AW + B_{u}Z & -W & * \\ CW + D_{u}Z & 0 & -I \end{bmatrix} < 0 \qquad (9)$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZW^{-1}$ e $\|H(z)\|_{2} = \mu$.

* **Prova:** Por complemento de Schur, (8) equivale a $X - B_{w}^{\top}W^{-1}B_{w} > 0$. Multiplicando (9) à direita por $T = \text{diag}(W^{-1}, W^{-1}, I)$ e à esquerda por $T^{\top}$, escolhendo $P = W^{-1}$ e $K = ZW^{-1}$ e aplicando complementos de Schur, obtém-se o gramiano de observabilidade discreto:
  $$(A + B_{u}K)^{\top}P(A + B_{u}K) - P + (C + D_{u}K)^{\top}(C + D_{u}K) < 0$$

### Caso Discreto (Dual)

#### Teorema 12
O sistema a tempo discreto (3) é estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ igual a $\mu$ se e somente se existirem $W = W^{\top} > 0$, $X = X^{\top} > 0$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ WC^{\top} + Z^{\top}D_{u}^{\top} & W \end{bmatrix} > 0 \qquad (10)$$
$$\begin{bmatrix} -W & * & * \\ WA^{\top} + Z^{\top}B_{u}^{\top} & -W & * \\ B_{w}^{\top} & 0 & -I \end{bmatrix} < 0 \qquad (11)$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZW^{-1}$ e $\|H(z)\|_{2} = \mu$.

* **Prova:** Por complemento de Schur, (10) equivale a $X - (C + D_{u}ZW^{-1})W(C + D_{u}ZW^{-1})^{\top} > 0$. Aplicando complementos de Schur a (11) com $K = ZW^{-1}$, obtém-se o gramiano de controlabilidade discreto:
  $$(A + B_{u}K)W(A + B_{u}K)^{\top} - W + B_{w}B_{w}^{\top} < 0$$

### Condições Equivalentes $\mathcal{H}_{2}$ (com Variáveis de Folga)

#### Lema 13 (Caso Contínuo Primal)
O sistema a tempo contínuo (3) é estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ igual a $\mu$ se e somente se, para um escalar $\xi > 0$ dado, existirem $W = W^{\top} > 0$, $X = X^{\top} > 0$, $G$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ B_{w} & G + G^{\top} - W \end{bmatrix} > 0$$
$$\begin{bmatrix} AG + G^{\top}A^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top} & * & * \\ W + \xi AG + \xi B_{u}Z - G^{\top} & -\xi G - \xi G^{\top} & * \\ CG + D_{u}Z & 0 & -I \end{bmatrix} < 0$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZG^{-1}$ e $\|H(s)\|_{2} = \mu$.

#### Lema 14 (Caso Contínuo Dual)
O sistema a tempo contínuo (3) é estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ igual a $\mu$ se e somente se, para um escalar $\xi > 0$ dado, existirem $W = W^{\top} > 0$, $X = X^{\top} > 0$, $G$, $Y$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ GC^{\top} + Z^{\top}D_{u}^{\top} & G + G^{\top} - W \end{bmatrix} > 0$$
$$\begin{bmatrix} AG + G^{\top}A^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top} & * & * \\ W + \xi G^{\top}A^{\top} + \xi Z^{\top}B_{u}^{\top} - G & -\xi G - \xi G^{\top} & * \\ Y^{\top}B_{w}^{\top} & 0 & I - Y - Y^{\top} \end{bmatrix} < 0$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZG^{-1}$ e $\|H(s)\|_{2} = \mu$.

#### Lema 15 (Caso Discreto Primal)
O sistema a tempo discreto (3) é estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ igual a $\mu$ se e somente se, para um escalar $|\xi| < 1$ dado, existirem $W = W^{\top} > 0$, $X = X^{\top} > 0$, $G$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ B_{w} & G + G^{\top} - W \end{bmatrix} > 0$$
$$\begin{bmatrix} \xi(AG + G^{\top}A^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top}) - W & * & * \\ AG + B_{u}Z - \xi G^{\top} & W - G - G^{\top} & * \\ CG + D_{u}Z & 0 & -I \end{bmatrix} < 0$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZG^{-1}$ e $\|H(z)\|_{2} = \mu$.

#### Lema 16 (Caso Discreto Dual)
O sistema a tempo discreto (3) é estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ igual a $\mu$ se e somente se, para um escalar $|\xi| < 1$ dado, existirem $W = W^{\top} > 0$, $X = X^{\top} > 0$, $G$, $Y$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ GC^{\top} + Z^{\top}D_{u}^{\top} & G + G^{\top} - W \end{bmatrix} > 0$$
$$\begin{bmatrix} \xi(AG + G^{\top}A^{\top} + B_{u}Z + Z^{\top}B_{u}^{\top}) - W & * & * \\ G^{\top}A^{\top} + Z^{\top}B_{u}^{\top} - \xi G & W - G - G^{\top} & * \\ Y^{\top}B_{w}^{\top} & 0 & I - Y - Y^{\top} \end{bmatrix} < 0$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZG^{-1}$ e $\|H(z)\|_{2} = \mu$.

---

## 5. Controle Robusto por Realimentação de Estados

Considere o sistema linear incerto:
$$\delta[x] = A(\alpha)x + B(\alpha)u, \quad (A, B)(\alpha) \in \mathcal{D} \qquad (12)$$
$$\mathcal{D} = \left\{ (A, B)(\alpha) : \sum_{i=1}^{N}\alpha_{i}(A, B)_{i}, \; \alpha \in \Lambda_{N} \right\}, \quad \Lambda_{N} = \left\{ \alpha \in \mathbb{R}^{N} : \sum_{i=1}^{N}\alpha_{i} = 1, \; \alpha_{i} \ge 0 \right\}$$

**Problema:** Determinar um ganho de realimentação robusto $K \in \mathbb{R}^{n_{u} \times n_{x}}$ tal que a lei de controle $u = Kx$ estabilize assintoticamente o sistema em malha fechada para todo $(A, B)(\alpha) \in \mathcal{D}$:
$$\delta[x] = (A(\alpha) + B(\alpha)K)x$$

* **Possíveis soluções:**
  * Estabilidade quadrática: $P(\alpha) = P$
  * Matrizes de Lyapunov afins: $P(\alpha) = \sum_{i=1}^{N}\alpha_{i}P_{i}, \; \alpha \in \Lambda_{N}$

### Estabilização Robusta via Estabilidade Quadrática

#### Teorema 17 (Caso Contínuo)
Considere o sistema contínuo (12). Se existirem matrizes $0 < W = W^{\top} \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$W > 0$$
$$A_{i}W + WA_{i}^{\top} + B_{i}Z + Z^{\top}B_{i}^{\top} < 0, \quad i = 1, \dots, N$$
então $K = ZW^{-1}$ assegura a estabilidade quadrática do sistema em malha fechada para todo $(A, B)(\alpha) \in \mathcal{D}$.

* **Prova:** Multiplicando a segunda desigualdade por $\alpha_{i}$ e somando de $1$ até $N$, reescrevendo e assumindo $K = ZW^{-1}$, tem-se:
  $$(A(\alpha) + B(\alpha)K)W + W(A(\alpha) + B(\alpha)K)^{\top} < 0, \quad \forall \alpha \in \Lambda_{N}$$

#### Teorema 18 (Caso Discreto)
Considere o sistema discreto (12). Se existirem matrizes $0 < W = W^{\top} \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$W > 0$$
$$\begin{bmatrix} -W & * \\ WA_{i}^{\top} + Z^{\top}B_{i}^{\top} & -W \end{bmatrix} < 0, \quad i = 1, \dots, N$$
então $K = ZW^{-1}$ assegura a estabilidade quadrática do sistema em malha fechada para todo $(A, B)(\alpha) \in \mathcal{D}$.

* **Prova:** Multiplicando a segunda desigualdade por $\alpha_{i}$, somando de $1$ até $N$, assumindo $K = ZW^{-1}$ e aplicando um complemento de Schur, tem-se:
  $$(A(\alpha) + B(\alpha)K)W(A(\alpha) + B(\alpha)K)^{\top} - W < 0, \quad \forall \alpha \in \Lambda_{N}$$

#### Considerações sobre Estabilidade Quadrática na Síntese
* Uma única matriz de Lyapunov deve certificar a estabilidade de todo o politopo em malha fechada, o que, em geral, é bastante conservador.
* Como o ganho de realimentação de estados é recuperado a partir da matriz de Lyapunov ($K = ZW^{-1}$), não é possível adotar estruturas mais gerais para $W(\alpha)$ nessa abordagem sem que o ganho $K$ dependa de $\alpha$.
* Abordagens utilizando **variáveis de folga** permitem separar a síntese do ganho de controle da matriz de Lyapunov.

### Estabilização Robusta Utilizando Matrizes de Lyapunov Afins

#### Teorema 19 (Caso Contínuo)
Para um escalar $\xi > 0$ dado, se existirem matrizes $0 < W_{i} = W_{i}^{\top} \in \mathbb{R}^{n_{x} \times n_{x}}$, $i = 1, \dots, N$, $X \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$\begin{bmatrix} A_{i}X + X^{\top}A_{i}^{\top} + B_{i}Z + Z^{\top}B_{i}^{\top} & * \\ W_{i} - X^{\top} + \xi(A_{i}X + B_{i}Z) & -\xi X - \xi X^{\top} \end{bmatrix} < 0, \quad i = 1, \dots, N$$
então $K = ZX^{-1}$ assegura a estabilidade robusta em malha fechada do sistema contínuo (12) para todo $(A, B)(\alpha) \in \mathcal{D}$.

* **Prova:** Multiplica-se a desigualdade por $\alpha_{i}$ e soma-se de $1$ até $N$. Multiplicando à direita por $T = \text{diag}(X^{-1}, X^{-1})$ e à esquerda por $T^{\top}$, tomando $K = ZX^{-1}$, $P(\alpha) = X^{-\top}W(\alpha)X^{-1}$, escolhendo ${\mathcal{B}^{\perp}}^{\top} = \begin{bmatrix} I & A^{\top}(\alpha) + K^{\top}B^{\top}(\alpha) \end{bmatrix}$ e multiplicando por $\mathcal{B}^{\perp}$ à direita e sua transposta à esquerda, chega-se a:
  $$(A(\alpha) + B(\alpha)K)^{\top}P(\alpha) + P(\alpha)(A(\alpha) + B(\alpha)K) < 0$$

#### Teorema 20 (Caso Discreto)
Para um escalar $|\xi| < 1$ dado, se existirem matrizes $0 < W_{i} = W_{i}^{\top} \in \mathbb{R}^{n_{x} \times n_{x}}$, $i = 1, \dots, N$, $X \in \mathbb{R}^{n_{x} \times n_{x}}$ e $Z \in \mathbb{R}^{n_{u} \times n_{x}}$ tais que:
$$\begin{bmatrix} \xi(A_{i}X + X^{\top}A_{i}^{\top} + B_{i}Z + Z^{\top}B_{i}^{\top}) - W_{i} & * \\ A_{i}X + B_{i}Z - \xi X^{\top} & W_{i} - X - X^{\top} \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
então $K = ZX^{-1}$ assegura a estabilidade robusta em malha fechada do sistema discreto (12) para todo $(A, B)(\alpha) \in \mathcal{D}$.

---

## 6. Controle Robusto com Custo Garantido $\mathcal{H}_{\infty}$

Considere o sistema linear incerto:
$$\delta[x] = A(\alpha)x + B_{u}(\alpha)u + B_{w}(\alpha)w$$
$$y = C(\alpha)x + D_{u}(\alpha)u + D_{w}(\alpha)w, \quad (A, B_{u}, B_{w}, C, D_{u}, D_{w})(\alpha) \in \mathcal{D} \qquad (13)$$

**Problema:** Determinar um ganho robusto estabilizante $K \in \mathbb{R}^{n_{u} \times n_{x}}$ tal que $u = Kx$ estabilize assintoticamente e minimize um limitante para a norma $\mathcal{H}_{\infty}$ do sistema em malha fechada para todo $(A, B_{u}, B_{w}, C, D_{u}, D_{w})(\alpha) \in \mathcal{D}$.

#### Teorema 21 (Caso Contínuo)
O sistema a tempo contínuo (13) é robustamente estabilizável por realimentação de estados com norma $\mathcal{H}_{\infty}$ limitada por $\gamma$ se existirem $W_{i} = W_{i}^{\top} > 0$, $i = 1, \dots, N$, $X$ e $Z$ tais que o problema convexo de otimização:
$$\min \gamma^{2}$$
$$\text{sujeito a:} \quad \begin{bmatrix} A_{i}X + X^{\top}A_{i}^{\top} + B_{ui}Z + Z^{\top}B_{ui}^{\top} & * & * & * \\ W_{i} - X^{\top} + \xi A_{i}X + \xi B_{ui}Z & -\xi X - \xi X^{\top} & * & * \\ C_{i}X + D_{ui}Z & 0 & -I & * \\ B_{wi}^{\top} & \xi B_{wi}^{\top} & D_{wi}^{\top} & -\gamma^{2}I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
seja factível para um escalar $\xi > 0$ arbitrário. Na solução ótima, $K = ZX^{-1}$ e $\|H(s)\|_{\infty} \le \gamma$.

#### Teorema 22 (Caso Discreto)
O sistema a tempo discreto (13) é robustamente estabilizável por realimentação de estados com norma $\mathcal{H}_{\infty}$ limitada por $\gamma$ se existirem $W_{i} = W_{i}^{\top} > 0$, $i = 1, \dots, N$, $X$ e $Z$ tais que o problema convexo de otimização:
$$\min \gamma^{2}$$
$$\text{sujeito a:} \quad \begin{bmatrix} \xi(A_{i}X + X^{\top}A_{i}^{\top} + B_{ui}Z + Z^{\top}B_{ui}^{\top}) - W_{i} & * & * & * \\ A_{i}X + B_{ui}Z - \xi X^{\top} & W_{i} - X - X^{\top} & * & * \\ C_{i}X + D_{ui}Z & 0 & -I & * \\ 0 & B_{wi}^{\top} & D_{wi}^{\top} & -\gamma^{2}I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
seja factível para um escalar $-1 < \xi < 1$ arbitrário. Na solução ótima, $K = ZX^{-1}$ e $\|H(z)\|_{\infty} \le \gamma$.

---

## 7. Controle Robusto com Custo Garantido $\mathcal{H}_{2}$

Considere o sistema linear incerto:
$$\delta[x] = A(\alpha)x + B_{u}(\alpha)u + B_{w}(\alpha)w$$
$$y = C(\alpha)x + D_{u}(\alpha)u, \quad (A, B_{u}, B_{w}, C, D_{u})(\alpha) \in \mathcal{D} \qquad (14)$$

**Problema:** Determinar um ganho robusto estabilizante $K \in \mathbb{R}^{n_{u} \times n_{x}}$ tal que $u = Kx$ estabilize assintoticamente e minimize um limitante para a norma $\mathcal{H}_{2}$ do sistema em malha fechada para todo $(A, B_{u}, B_{w}, C, D_{u})(\alpha) \in \mathcal{D}$.

#### Teorema 23 (Caso Contínuo – Primal)
O sistema a tempo contínuo (14) é robustamente estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ limitada por $\mu$ se, para um escalar $\xi > 0$ dado, existirem $W_{i} = W_{i}^{\top} > 0$, $i = 1, \dots, N$, $X = X^{\top} > 0$, $G$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ B_{wi} & G + G^{\top} - W_{i} \end{bmatrix} > 0, \quad i = 1, \dots, N$$
$$\begin{bmatrix} A_{i}G + G^{\top}A_{i}^{\top} + B_{ui}Z + Z^{\top}B_{ui}^{\top} & * & * \\ W_{i} + \xi A_{i}G + \xi B_{ui}Z - G^{\top} & -\xi G - \xi G^{\top} & * \\ C_{i}G + D_{ui}Z & 0 & -I \end{bmatrix} < 0, \quad i = 1, \dots, N$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZG^{-1}$ e $\|H(s)\|_{2} \le \mu$.

#### Teorema 24 (Caso Contínuo – Dual)
O sistema a tempo contínuo (14) é robustamente estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ limitada por $\mu$ se, para um escalar $\xi > 0$ dado, existirem $W_{i} = W_{i}^{\top} > 0$, $i = 1, \dots, N$, $X = X^{\top} > 0$, $G$, $Y$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ GC_{i}^{\top} + Z^{\top}D_{ui}^{\top} & G + G^{\top} - W_{i} \end{bmatrix} > 0, \quad \forall i = 1, \dots, N$$
$$\begin{bmatrix} A_{i}G + G^{\top}A_{i}^{\top} + B_{ui}Z + Z^{\top}B_{ui}^{\top} & * & * \\ W_{i} + \xi G^{\top}A_{i}^{\top} + \xi Z^{\top}B_{ui}^{\top} - G & -\xi G - \xi G^{\top} & * \\ Y^{\top}B_{wi}^{\top} & 0 & I - Y - Y^{\top} \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZG^{-1}$ e $\|H(s)\|_{2} \le \mu$.

#### Teorema 25 (Caso Discreto – Primal)
O sistema a tempo discreto (14) é robustamente estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ limitada por $\mu$ se, para um escalar $|\xi| < 1$ dado, existirem $W_{i} = W_{i}^{\top} > 0$, $i = 1, \dots, N$, $X = X^{\top} > 0$, $G$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ B_{wi} & G + G^{\top} - W_{i} \end{bmatrix} > 0, \quad \forall i = 1, \dots, N$$
$$\begin{bmatrix} \xi(A_{i}G + G^{\top}A_{i}^{\top} + B_{ui}Z + Z^{\top}B_{ui}^{\top}) - W_{i} & * & * \\ A_{i}G + B_{ui}Z - \xi G^{\top} & W_{i} - G - G^{\top} & * \\ C_{i}G + D_{ui}Z & 0 & -I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZG^{-1}$ e $\|H(z)\|_{2} \le \mu$.

#### Teorema 26 (Caso Discreto – Dual)
O sistema a tempo discreto (14) é robustamente estabilizável por realimentação de estados com norma $\mathcal{H}_{2}$ limitada por $\mu$ se, para um escalar $|\xi| < 1$ dado, existirem $W_{i} = W_{i}^{\top} > 0$, $i = 1, \dots, N$, $X = X^{\top} > 0$, $G$, $Y$ e $Z$ tais que o problema convexo de otimização:
$$\min \mu^{2}$$
$$\text{sujeito a:} \quad \mu^{2} - \text{Tr}(X) > 0$$
$$\begin{bmatrix} X & * \\ GC_{i}^{\top} + Z^{\top}D_{ui}^{\top} & G + G^{\top} - W_{i} \end{bmatrix} > 0, \quad \forall i = 1, \dots, N$$
$$\begin{bmatrix} \xi(A_{i}G + G^{\top}A_{i}^{\top} + B_{ui}Z + Z^{\top}B_{ui}^{\top}) - W_{i} & * & * \\ G^{\top}A_{i}^{\top} + Z^{\top}B_{ui}^{\top} - \xi G & W_{i} - G - G^{\top} & * \\ Y^{\top}B_{wi}^{\top} & 0 & I - Y - Y^{\top} \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
seja factível. Na solução ótima, $\mu^{2} = \text{Tr}(X)$, $K = ZG^{-1}$ e $\|H(z)\|_{2} \le \mu$.

---

## 8. Comentários Finais

* Resultados sem a utilização de variáveis de folga para cômputo de custo garantido podem ser obtidos a partir das condições reportadas nos **Teoremas 5, 6, 9, 10, 11 e 12**, avaliadas para cada vértice do sistema incerto.
* Quando trabalhamos com sistemas incertos (ou variantes no tempo), as condições perdem a necessidade e passam a ser **somente suficientes**. Isso significa que, caso as condições não sejam verificadas, pode ser necessário buscar outras estruturas para o funcional de Lyapunov (ou para as matrizes de folga) de modo a encontrar uma solução.
* Note que os valores obtidos para $\gamma$ e $\mu$ (custos garantidos $\mathcal{H}_{\infty}$ e $\mathcal{H}_{2}$, respectivamente) são limitantes superiores para as normas.
* Como a própria designação sugere, os limitantes superiores são os máximos valores esperados para o sistema incerto (supondo condições iniciais nulas). Caso valores mais elevados sejam encontrados, é preciso rever a síntese do controlador.