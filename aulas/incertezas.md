# Incertezas e Estabilidade Robusta
**Prof. Luciano Frezzato**  
Escola Politécnica — Universidade de São Paulo

---

## 1. Incertezas

### Incertezas Paramétricas
* Considere um sistema representado em espaço de estados na forma:
  $$\delta[x] = A(\rho)x + B(\rho)u$$
  $$y = C(\rho)x + D(\rho)u$$
* $\rho$ é um vetor de incertezas paramétricas dado por:
  $$\rho \triangleq \begin{bmatrix} \rho_{1} & \cdots & \rho_{p} \end{bmatrix}^{T}$$
  desconhecido (e possivelmente variante no tempo), mas limitado, ou seja:
  $$\rho \in [\underline{\rho_{1}}, \overline{\rho_{1}}] \times \dots \times [\underline{\rho_{p}}, \overline{\rho_{p}}]$$

**Exemplo:**
$$\dot{x} = A(\rho)x, \quad A(\rho) = \begin{bmatrix} -1 & 2\rho_{1} \\ -\frac{1}{\rho_{1}+1} & 3\rho_{2}-4 \end{bmatrix}$$
com $\rho_{1} \in [-0.5, 1]$ e $\rho_{2} \in [-1, 1]$.

---

### Incertezas Paramétricas – Representações

#### 1. Representação Afim
$$A(\rho) = A_{0} + \rho_{1}A_{1} + \cdots + \rho_{p}A_{p}, \quad \rho_{i} \in [\underline{\rho_{i}}, \overline{\rho_{i}}], \quad i = 1, \dots, p$$

**Exemplo:**
$$A(\rho) = \begin{bmatrix} -1 & 2\rho_{1} \\ -\frac{1}{\rho_{1}+1} & 3\rho_{2}-4 \end{bmatrix} = \begin{bmatrix} -1 & 0 \\ 0 & -4 \end{bmatrix} + \rho_{1}\begin{bmatrix} 0 & 2 \\ 0 & 0 \end{bmatrix} + \rho_{2}\begin{bmatrix} 0 & 0 \\ 0 & 3 \end{bmatrix} + \rho_{3}\begin{bmatrix} 0 & 0 \\ -1 & 0 \end{bmatrix}$$
onde $\rho_{3} = \frac{1}{\rho_{1}+1}$, com $\rho_{1} \in [-0.5, 1]$, $\rho_{2} \in [-1, 1]$ e $\rho_{3} \in [0.5, 2]$.

#### 2. Representação Multi-Afim
$$A(\rho) = A_{0} + \sum_{i=1}^{p}\rho_{i}A_{i} + \sum_{i \ne j}\rho_{i}\rho_{j}A_{ij} + \cdots, \quad \rho_{i} \in [\underline{\rho_{i}}, \overline{\rho_{i}}]$$

#### 3. Representação Polinomial
$$A(\rho) = A_{0} + \sum_{i=1}^{p}\rho_{i}A_{i} + \sum_{i \ne j}\rho_{i}\rho_{j}A_{ij} + \sum_{i=1}^{p}\rho_{i}^{2}B_{i} + \sum_{i \ne j}\rho_{i}^{2}\rho_{j}B_{ij} + \cdots, \quad \rho_{i} \in [\underline{\rho_{i}}, \overline{\rho_{i}}]$$

#### 4. Representação Politópica
$$A(\alpha) = \alpha_{1}A_{1} + \cdots + \alpha_{N}A_{N}, \quad \alpha \in \Lambda_{N}, \quad A(\alpha) \in \mathcal{D}$$

* **Simplex unitário $\Lambda_{N}$:**
  $$\Lambda_{N} = \left\{ \alpha \in \mathbb{R}^{N} : \sum_{i=1}^{N}\alpha_{i} = 1, \; \alpha_{i} \ge 0 \right\}$$
  $$\mathcal{D} \triangleq \left\{ A(\alpha) : A(\alpha) = \sum_{i=1}^{N}\alpha_{i}A_{i}, \; \alpha \in \Lambda_{N} \right\}$$
* O domínio $\mathcal{D}$ é um conjunto politópico (convexo e fechado).
* O politopo também pode ser representado pela combinação convexa de seus vértices (envelope convexo):
  $$\mathcal{D} = co\{A_{1}, A_{2}, \dots, A_{N}\}$$
* Para sistemas com incerteza paramétrica, uma representação politópica pode ser obtida pela combinação convexa dos extremos das incertezas.

**Exemplo:**
O sistema:
$$x_{k+1} = A(\rho)x_{k}, \quad A(\rho) = \begin{bmatrix} -0.5 & 2\rho_{1} \\ -\frac{\rho_{1}}{3} & 0.2 - 3\rho_{2} \end{bmatrix}, \quad \rho_{1} \in [-0.75, 1.2], \quad \rho_{2} \in [-0.3, 0.3]$$
pode ser representado por:
$$x_{k+1} = A(\alpha)x_{k}, \quad A(\alpha) = \alpha_{1}A_{1} + \alpha_{2}A_{2} + \alpha_{3}A_{3} + \alpha_{4}A_{4}, \quad \alpha \in \Lambda_{4}$$
com os vértices $A_{i}$ obtidos a partir de $A(\rho_{1}, \rho_{2})$ avaliada nos valores extremos:
* $A_{1} = A(-0.75, -0.3)$
* $A_{2} = A(-0.75, 0.3)$
* $A_{3} = A(1.2, -0.3)$
* $A_{4} = A(1.2, 0.3)$

> **Problema:** O número de vértices cresce exponencialmente com o número de incertezas (para $p$ incertezas, há $2^{p}$ vértices).

---

### Incertezas Limitadas em Norma
* Seja o modelo incerto de um sistema:
  $$\delta[x] = (A + \Delta A)x + (B + \Delta B)u, \quad \Delta(\cdot) \triangleq E_{(\cdot)}\Delta F_{(\cdot)}$$
  em que $\Delta$ é uma matriz desconhecida (em geral bloco-diagonal), satisfazendo $\|\Delta\| \le 1$, e $E_{(\cdot)}$ e $F_{(\cdot)}$ são matrizes conhecidas que indicam as direções de entrada de $\Delta$.

**Exemplo:**
Seja:
$$A(\rho) = \begin{bmatrix} 0 & \rho_{1}-1 \\ \rho_{2} & 0 \end{bmatrix}, \quad B(\rho) = \begin{bmatrix} \rho_{1} \\ 1-\rho_{2} \end{bmatrix}$$
com $|\rho_{1} - 0.5| \le 0.3$ e $|\rho_{2} - 0.5| \le 0.3$ ($\rho_{1} = \rho_{2} = 0.5$ são valores nominais). Então:
$$A + \Delta A = \begin{bmatrix} 0 & -0.5 \\ 0.5 & 0 \end{bmatrix} + \begin{bmatrix} 0.3 & 0 \\ 0 & 0.3 \end{bmatrix}\Delta\begin{bmatrix} 0 & 1 \\ 1 & 0 \end{bmatrix}$$
$$B + \Delta B = \begin{bmatrix} 0.5 \\ 0.5 \end{bmatrix} + \begin{bmatrix} 0.3 & 0 \\ 0 & 0.3 \end{bmatrix}\Delta\begin{bmatrix} 1 \\ -1 \end{bmatrix}$$
onde:
$$\Delta = \begin{bmatrix} \frac{\rho_{1}-0.5}{0.3} & 0 \\ 0 & \frac{\rho_{2}-0.5}{0.3} \end{bmatrix}, \quad \|\Delta\| \le 1$$

---

## 2. Estabilidade

### Sistemas Contínuos
* O sistema linear contínuo incerto:
  $$\dot{x} = A(\cdot)x, \quad A(\cdot) \in \mathcal{D}$$
  é assintoticamente estável se a seguinte condição for verificada para todo $A(\cdot) \in \mathcal{D}$:
  $$\lim_{t\rightarrow\infty} x(t) \rightarrow 0, \quad \forall x(0)$$
* Para sistemas invariantes no tempo, a condição acima é equivalente a:
  $$\max_{i} \text{Re}\{\lambda_{i}(A(\cdot))\} < 0, \quad i = 1, \dots, n, \quad \forall A(\cdot) \in \mathcal{D}$$

### Sistemas Discretos
* O sistema linear discreto incerto:
  $$x_{k+1} = A(\cdot)x_{k}, \quad A(\cdot) \in \mathcal{D}$$
  é assintoticamente estável se a seguinte condição for verificada para todo $A(\cdot) \in \mathcal{D}$:
  $$\lim_{k\rightarrow\infty} x_{k} \rightarrow 0, \quad \forall x_{0}$$
* Para sistemas invariantes no tempo, a condição acima é equivalente a:
  $$\max_{i} |\lambda_{i}(A(\cdot))| < 1, \quad i = 1, \dots, n, \quad \forall A(\cdot) \in \mathcal{D}$$

> **Limitação:** Infelizmente, todos os testes anteriores possuem dimensão infinita, isto é, devem ser verificados para todo valor do parâmetro incerto (inviável na prática).

---

### Estabilidade Robusta
* Considerando incertezas na forma politópica, um teste **necessário** para garantir a estabilidade robusta de um sistema é verificar se os vértices são todos estáveis.
* Todavia, isso **não garante** a estabilidade do politopo.

**Exemplo:**
$$A_{1} = \begin{bmatrix} -1 & 3 \\ 0 & -1 \end{bmatrix}, \quad A_{2} = \begin{bmatrix} -1 & 0 \\ 3 & -1 \end{bmatrix}$$
Os autovalores dos vértices são estáveis:
$$\lambda(A_{1}) = \lambda(A_{2}) = -1, -1$$
Mas a combinação convexa média possui autovalor no semiplano direito (instável):
$$\lambda\left(\frac{A_{1}+A_{2}}{2}\right) = -2.5, \; 0.5$$

* **Problema:** Como certificar a estabilidade robusta de um sistema incerto por meio de um teste de dimensão finita?
* **Uma solução:** Teoria de estabilidade de Lyapunov e LMIs (*Linear Matrix Inequalities*).

---

### LMIs Dependentes de Parâmetros: Caso Contínuo
* Seja o sistema $\dot{x} = A(\alpha)x$, para todo $A(\alpha) \in \mathcal{D}$, com $\alpha \in \Lambda_{N}$ variante ou invariante no tempo.
* Considere a função candidata $V(x(t)) = x(t)^{\top}P(\alpha(t))x(t) > 0$, cuja derivada é:
  $$\dot{V}(x) = \dot{x}^{\top}P(\alpha(t))x + x^{\top}P(\alpha(t))\dot{x} + x^{\top}\dot{P}(\alpha(t))x$$
  $$= x^{\top}\left(A^{\top}(\alpha(t))P(\alpha(t)) + P(\alpha(t))A(\alpha(t)) + \dot{P}(\alpha(t))\right)x$$
* Então, se existir $P(\alpha(t)) = P^{\top}(\alpha(t)) > 0$ tal que:
  $$A^{\top}(\alpha(t))P(\alpha(t)) + P(\alpha(t))A(\alpha(t)) + \dot{P}(\alpha(t)) < 0$$
  o sistema $\dot{x} = A(\alpha)x$ é assintoticamente estável $\forall A(\alpha) \in \mathcal{D}$. *(Questão: Como determinar $\dot{P}(\alpha(t))$?)*

* **Caso invariante no tempo:** A condição anterior se resume a:
  $$P(\alpha) > 0$$
  $$A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) < 0, \quad \forall \alpha \in \Lambda_{N}$$
  * Essa condição é necessária e suficiente para garantir a estabilidade assintótica de $A(\alpha) \in \mathcal{D}$, mas ainda é de dimensão infinita.
  * Condições suficientes (finitas) para a estabilidade robusta de $A(\alpha) \in \mathcal{D}$ podem ser obtidas fixando-se estruturas para $P(\alpha)$. Se tais condições forem factíveis, tem-se um certificado de estabilidade robusta.

---

### LMIs Dependentes de Parâmetros: Caso Discreto
* Seja o sistema $x_{k+1} = A(\alpha)x_{k}$, para todo $A(\alpha) \in \mathcal{D}$, com $\alpha \in \Lambda_{N}$ variante ou invariante no tempo.
* Considere a função candidata $V(x_{k}) = x_{k}^{\top}P(\alpha_{k})x_{k} > 0$, cuja primeira diferença é:
  $$\Delta V(x_{k}) = x_{k+1}^{\top}P(\alpha_{k+1})x_{k+1} - x_{k}^{\top}P(\alpha_{k})x_{k}$$
  $$= x_{k}^{\top}\left(A^{\top}(\alpha_{k})P(\alpha_{k+1})A(\alpha_{k}) - P(\alpha_{k})\right)x_{k}$$
* Então, se existir $P(\alpha_{k}) = P^{\top}(\alpha_{k}) > 0$ tal que:
  $$A^{\top}(\alpha_{k})P(\alpha_{k+1})A(\alpha_{k}) - P(\alpha_{k}) < 0$$
  o sistema $x_{k+1} = A(\alpha_{k})x_{k}$ é assintoticamente estável $\forall A(\alpha) \in \mathcal{D}$. *(Questão: Qual a estrutura de $P(\alpha_{k})$?)*

* **Caso invariante no tempo:** A condição anterior se resume a:
  $$P(\alpha) > 0$$
  $$A^{\top}(\alpha)P(\alpha)A(\alpha) - P(\alpha) < 0, \quad \forall \alpha \in \Lambda_{N}$$
  * Essa condição é necessária e suficiente, porém de dimensão infinita. Condições suficientes (finitas) são obtidas fixando-se estruturas para $P(\alpha)$.

---

### Condições Finitas — Estabilidade Quadrática (EQ)
Considere um sistema incerto na forma politópica $A(\alpha) = \sum_{i=1}^{N}\alpha_{i}A_{i}$, $\alpha \in \Lambda_{N}$. Uma primeira aproximação é supor a existência de uma única matriz $P = P^{\top} > 0$ para certificar a estabilidade de todo o domínio politópico, metodologia conhecida como **Estabilidade Quadrática (EQ)**.

#### Teorema 1 (Estabilidade Quadrática: Caso Contínuo)
O sistema $\dot{x} = A(\alpha)x$ é assintoticamente estável $\forall \alpha \in \Lambda_{N}$ se existir uma matriz $P = P^{\top} > 0$ tal que:
$$A_{i}^{\top}P + PA_{i} < 0, \quad i = 1, \dots, N$$

* **Prova:** Multiplique a desigualdade por $\alpha_{i} \ge 0$ e some de $1$ até $N$:
  $$\left(\sum_{i=1}^{N}\alpha_{i}A_{i}\right)^{\top}P + P\left(\sum_{i=1}^{N}\alpha_{i}A_{i}\right) = A^{\top}(\alpha)P + PA(\alpha) < 0$$

#### Teorema 2 (Estabilidade Quadrática: Caso Discreto)
O sistema $x_{k+1} = A(\alpha)x_{k}$ é assintoticamente estável $\forall \alpha \in \Lambda_{N}$ se existir uma matriz $P = P^{\top} > 0$ tal que:
$$\begin{bmatrix} -P & A_{i}^{\top}P \\ PA_{i} & -P \end{bmatrix} < 0, \quad i = 1, \dots, N$$

* **Prova:** Multiplique a desigualdade por $\alpha_{i} \ge 0$ e some de $1$ até $N$:
  $$\begin{bmatrix} -\left(\sum_{i=1}^{N}\alpha_{i}\right)P & \left(\sum_{i=1}^{N}\alpha_{i}A_{i}\right)^{\top}P \\ P\left(\sum_{i=1}^{N}\alpha_{i}A_{i}\right) & -\left(\sum_{i=1}^{N}\alpha_{i}\right)P \end{bmatrix} = \begin{bmatrix} -P & A^{\top}(\alpha)P \\ PA(\alpha) & -P \end{bmatrix} < 0$$
  Aplicando um complemento de Schur à desigualdade acima, tem-se:
  $$A^{\top}(\alpha)PA(\alpha) - P < 0$$

**Comentários sobre Estabilidade Quadrática:**
* Permite a obtenção de um conjunto finito de LMIs que, quando verificadas, certificam a estabilidade robusta do sistema incerto.
* Trata-se de uma condição **apenas suficiente** para a estabilidade robusta.
* Uma única função de Lyapunov é usada para verificar a estabilidade de todo o domínio incerto (pode ser utilizada também para sistemas variantes no tempo).
* O resultado pode ser **conservador** na avaliação de domínios de estabilidade, principalmente no caso de sistemas invariantes no tempo ou quando as taxas de variação dos parâmetros são conhecidas e limitadas.
* Outras escolhas para $P(\alpha)$ ou formas diferentes para $V(x)$ podem reduzir o conservadorismo: funções de Lyapunov poliedrais, quadráticas por partes, integrais, afins, polinomiais, dentre outras.

---

### Funções de Lyapunov Dependentes do Parâmetro
Para reduzir o conservadorismo das condições de análise, pode-se assumir dependência paramétrica da função de Lyapunov. Uma primeira aproximação consiste em assumir que a matriz de Lyapunov depende de forma **afim** no parâmetro incerto $\alpha$:
$$P(\alpha) = \sum_{i=1}^{N}\alpha_{i}P_{i}, \quad \alpha \in \Lambda_{N}$$

#### Teorema 3 (Condições Dependentes de Parâmetros: Caso Contínuo)
O sistema $\dot{x} = A(\alpha)x$ é assintoticamente estável $\forall \alpha \in \Lambda_{N}$ se existirem matrizes $P_{i} = P_{i}^{\top} > 0$, $i = 1, \dots, N$, tais que:
$$A_{i}^{\top}P_{i} + P_{i}A_{i} < 0, \quad i = 1, \dots, N$$
$$A_{i}^{\top}P_{j} + P_{j}A_{i} + A_{j}^{\top}P_{i} + P_{i}A_{j} < 0, \quad 1 \le i < j \le N$$

* **Prova:** Multiplique a primeira desigualdade por $\alpha_{i}^{2} \ge 0$ e some de $1$ até $N$. Multiplique a segunda desigualdade por $\alpha_{i}\alpha_{j} \ge 0$ e some para todo $i = 1, \dots, N-1$ e $j = i+1, \dots, N$. Combinando as duas desigualdades:
  $$\sum_{i=1}^{N}\alpha_{i}^{2}(A_{i}^{\top}P_{i} + P_{i}A_{i}) + \sum_{i=1}^{N-1}\sum_{j=i+1}^{N}\alpha_{i}\alpha_{j}(A_{i}^{\top}P_{j} + P_{j}A_{i} + A_{j}^{\top}P_{i} + P_{i}A_{j}) = A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) < 0$$

#### Teorema 4 (Condições Dependentes de Parâmetros: Caso Discreto)
O sistema $x_{k+1} = A(\alpha)x_{k}$ é assintoticamente estável $\forall \alpha \in \Lambda_{N}$ se existirem matrizes $P_{i} = P_{i}^{\top} > 0$, $i = 1, \dots, N$, tais que:
$$\begin{bmatrix} -P_{i} & A_{i}^{\top}P_{i} \\ P_{i}A_{i} & -P_{i} \end{bmatrix} < 0, \quad i = 1, \dots, N$$
$$\begin{bmatrix} -P_{i} - P_{j} & A_{i}^{\top}P_{j} + A_{j}^{\top}P_{i} \\ P_{j}A_{i} + P_{i}A_{j} & -P_{i} - P_{j} \end{bmatrix} < 0, \quad 1 \le i < j \le N$$

* **Prova:** Multiplique a primeira desigualdade por $\alpha_{i}^{2} \ge 0$ e some de $1$ até $N$. Multiplique a segunda desigualdade por $\alpha_{i}\alpha_{j} \ge 0$ e some para todo $i = 1, \dots, N-1$ e $j = i+1, \dots, N$. Combinando as duas desigualdades:
  $$\sum_{i=1}^{N}\alpha_{i}^{2}\begin{bmatrix} -P_{i} & A_{i}^{\top}P_{i} \\ P_{i}A_{i} & -P_{i} \end{bmatrix} + \sum_{i=1}^{N-1}\sum_{j=i+1}^{N}\alpha_{i}\alpha_{j}\begin{bmatrix} -P_{i} - P_{j} & A_{i}^{\top}P_{j} + A_{j}^{\top}P_{i} \\ P_{j}A_{i} + P_{i}A_{j} & -P_{i} - P_{j} \end{bmatrix} = \begin{bmatrix} -P(\alpha) & A^{\top}(\alpha)P(\alpha) \\ P(\alpha)A(\alpha) & -P(\alpha) \end{bmatrix} < 0$$
  Aplicando um complemento de Schur à desigualdade acima, tem-se:
  $$A^{\top}(\alpha)P(\alpha)A(\alpha) - P(\alpha) < 0$$

**Comentários:**
* A estabilidade dos vértices continua sendo condição necessária para garantir a estabilidade robusta do politopo.
* Neste caso, a estabilidade de cada vértice é certificada por meio de uma matriz de Lyapunov própria, mas deve-se considerar as combinações dois a dois para prover o certificado.
* O resultado é menos conservador do que com o uso de uma função quadrática única.
* Resultados ainda menos conservadores podem ser obtidos utilizando graus maiores da dependência paramétrica, ao preço de um aumento no número de condições a serem verificadas.

---

### Estabilidade com Incerteza Limitada em Norma
Considere o sistema linear incerto:
$$\dot{x} = (A + E_{A}\Delta F_{A})x, \quad \|\Delta\| \le 1$$
Utilizando uma função de Lyapunov $V(x) = x^{\top}Px$, com $P = P^{\top} > 0$, tem-se:
$$\dot{V}(x) = \dot{x}^{\top}Px + x^{\top}P\dot{x} = x^{\top}\left[(A + E_{A}\Delta F_{A})^{\top}P + P(A + E_{A}\Delta F_{A})\right]x$$
$$= x^{\top}\left(A^{\top}P + PA + F_{A}^{\top}\Delta^{\top}E_{A}^{\top}P + PE_{A}\Delta F_{A}\right)x$$

#### Lema 5 (Produto Cruzado – Matrizes)
Para um escalar $\epsilon > 0$ dado e matrizes $X$ e $Y$ de dimensões compatíveis, tem-se:
$$X^{\top}Y + Y^{\top}X \le \frac{1}{\epsilon}X^{\top}X + \epsilon Y^{\top}Y$$

* **Prova:**
  $$\left(\frac{1}{\sqrt{\epsilon}}X - \sqrt{\epsilon}Y\right)^{\top}\left(\frac{1}{\sqrt{\epsilon}}X - \sqrt{\epsilon}Y\right) \ge 0 \implies \frac{1}{\epsilon}X^{\top}X + \epsilon Y^{\top}Y - X^{\top}Y - Y^{\top}X \ge 0$$

* Escolhendo $X = E_{A}^{\top}P$ e $Y = \Delta F_{A}$, e aplicando o Lema 5 à desigualdade:
  $$\dot{V}(x) \le x^{\top}\left(A^{\top}P + PA + \frac{1}{\epsilon}PE_{A}E_{A}^{\top}P + \epsilon F_{A}^{\top}\Delta^{\top}\Delta F_{A}\right)x \le x^{\top}\left(A^{\top}P + PA + \frac{1}{\epsilon}PE_{A}E_{A}^{\top}P + \epsilon F_{A}^{\top}F_{A}\right)x < 0$$
* Aplicando um complemento de Schur, a estabilidade robusta do sistema incerto pode ser certificada por meio das seguintes condições (para um certo $\epsilon > 0$ dado):
  $$P > 0$$
  $$\begin{bmatrix} A^{\top}P + PA + \epsilon F_{A}^{\top}F_{A} & PE_{A} \\ E_{A}^{\top}P & -\epsilon I \end{bmatrix} < 0$$

---

## 3. Custo Garantido

Considere um sistema incerto, contínuo ou discreto, descrito na forma paramétrica:
$$\delta[x] = A(\alpha)x + B(\alpha)w$$
$$y = C(\alpha)x + D(\alpha)w$$
em que $(A, B, C, D)(\alpha) \in \mathcal{D}$, $\alpha \in \Lambda_{N}$. Deseja-se determinar um limitante superior (**custo garantido**) para a norma $\mathcal{H}_{\infty}$ ou $\mathcal{H}_{2}$ (neste caso com $D(\alpha) = 0$ no caso contínuo) do sistema incerto.

---

### Custo Garantido $\mathcal{H}_{\infty}$: Caso Contínuo

#### Bounded Real Lemma para Sistemas Incertos
Se existirem $P(\alpha) = P^{\top}(\alpha) > 0$ e $\gamma > 0$ tais que:
$$\begin{bmatrix} A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) + C^{\top}(\alpha)C(\alpha) & P(\alpha)B(\alpha) + C^{\top}(\alpha)D(\alpha) \\ B^{\top}(\alpha)P(\alpha) + D^{\top}(\alpha)C(\alpha) & D^{\top}(\alpha)D(\alpha) - \gamma^{2}I \end{bmatrix} < 0$$
ou, por meio de um complemento de Schur:
$$\begin{bmatrix} A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) & * & * \\ B^{\top}(\alpha)P(\alpha) & -\gamma^{2}I & * \\ C(\alpha) & D(\alpha) & -I \end{bmatrix} < 0$$
$\forall (A, B, C, D)(\alpha) \in \mathcal{D}$, então $\gamma$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{\infty}$ do sistema contínuo. Varrendo todo o espaço paramétrico em $\alpha$, determina-se o mínimo valor de $\gamma$ (custo garantido ótimo).

#### Teorema 6 ($\mathcal{H}_{\infty}$ e Estabilidade Quadrática: Caso Contínuo)
Assumindo uma matriz de Lyapunov constante, se existirem $P = P^{\top} > 0$ e $\gamma > 0$ tais que:
$$\begin{bmatrix} A_{i}^{\top}P + PA_{i} & * & * \\ B_{i}^{\top}P & -\gamma^{2}I & * \\ C_{i} & D_{i} & -I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
então $\gamma$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{\infty}$ do sistema contínuo.

> **Questão:** Adotando uma estrutura afim para o funcional de Lyapunov, isto é, $P(\alpha) = \sum_{i=1}^{N}\alpha_{i}P_{i}$, qual seria um conjunto de condições finitas que, caso verificadas, garantiriam um custo garantido $\mathcal{H}_{\infty}$ para o sistema contínuo?

---

### Custo Garantido $\mathcal{H}_{\infty}$: Caso Discreto

#### Bounded Real Lemma para Sistemas Incertos
Se existirem $P(\alpha) = P^{\top}(\alpha) > 0$ e $\gamma > 0$ tais que:
$$\begin{bmatrix} -P(\alpha) & * & * & * \\ P(\alpha)A(\alpha) & -P(\alpha) & * & * \\ 0 & B^{\top}(\alpha)P(\alpha) & -I & * \\ C(\alpha) & 0 & D(\alpha) & -\gamma^{2}I \end{bmatrix} < 0$$
$\forall (A, B, C, D)(\alpha) \in \mathcal{D}$, então $\gamma$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{\infty}$ do sistema discreto.

#### Teorema 7 ($\mathcal{H}_{\infty}$ e Estabilidade Quadrática: Caso Discreto)
Assumindo uma matriz de Lyapunov constante, se existirem $P = P^{\top} > 0$ e $\gamma > 0$ tais que:
$$\begin{bmatrix} -P & * & * & * \\ PA_{i} & -P & * & * \\ 0 & B_{i}^{\top}P & -I & * \\ C_{i} & 0 & D_{i} & -\gamma^{2}I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
então $\gamma$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{\infty}$ do sistema discreto.

> **Questão:** Adotando uma estrutura afim para o funcional de Lyapunov, isto é, $P(\alpha) = \sum_{i=1}^{N}\alpha_{i}P_{i}$, qual seria um conjunto de condições finitas que, caso verificadas, garantiriam um custo garantido $\mathcal{H}_{\infty}$ para o sistema discreto?

---

### Custo Garantido $\mathcal{H}_{2}$: Caso Contínuo

#### Teorema 8 (Gramiano de Observabilidade)
Se existirem $P(\alpha) = P^{\top}(\alpha) > 0$, $X > 0$ e $\mu > 0$ tais que:
$$\mu^{2} \ge \text{Tr}(X)$$
$$X - B^{\top}(\alpha)P(\alpha)B(\alpha) > 0$$
$$A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) + C^{\top}(\alpha)C(\alpha) < 0$$
$\forall (A, B, C)(\alpha) \in \mathcal{D}$, então $\mu$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{2}$ do sistema contínuo.

#### Teorema 9 (Gramiano de Controlabilidade)
Se existirem $W(\alpha) = W^{\top}(\alpha) > 0$, $X > 0$ e $\mu > 0$ tais que:
$$\mu^{2} \ge \text{Tr}(X)$$
$$X - C(\alpha)W(\alpha)C^{\top}(\alpha) > 0$$
$$A(\alpha)W(\alpha) + W(\alpha)A^{\top}(\alpha) + B(\alpha)B^{\top}(\alpha) < 0$$
$\forall (A, B, C)(\alpha) \in \mathcal{D}$, então $\mu$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{2}$ do sistema contínuo.

> **Nota:** Para a norma $\mathcal{H}_{2}$ ser finita no caso contínuo, é necessário que não haja o termo de transmissão direta de $w$ para $y$, isto é, $D(\alpha) = 0$.

#### Condições Finitas (Estabilidade Quadrática): Caso Contínuo

##### Teorema 10 (Gramiano de Observabilidade)
Se existirem $P = P^{\top} > 0$, $X > 0$ e $\mu > 0$ tais que:
$$\mu^{2} \ge \text{Tr}(X)$$
$$\begin{bmatrix} X & B_{i}^{\top}P \\ PB_{i} & P \end{bmatrix} > 0$$
$$\begin{bmatrix} A_{i}^{\top}P + PA_{i} & C_{i}^{\top} \\ C_{i} & -I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
então $\mu$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{2}$ do sistema contínuo.

##### Teorema 11 (Gramiano de Controlabilidade)
Se existirem $W = W^{\top} > 0$, $X > 0$ e $\mu > 0$ tais que:
$$\mu^{2} \ge \text{Tr}(X)$$
$$\begin{bmatrix} X & C_{i}W \\ WC_{i}^{\top} & W \end{bmatrix} > 0$$
$$\begin{bmatrix} A_{i}W + WA_{i}^{\top} & B_{i} \\ B_{i}^{\top} & -I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
então $\mu$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{2}$ do sistema contínuo.

> **Questão:** Adotando uma estrutura afim para o funcional de Lyapunov, isto é, $P(\alpha) = \sum_{i=1}^{N}\alpha_{i}P_{i}$, qual seria um conjunto de condições finitas que, caso verificadas, garantiriam um custo garantido $\mathcal{H}_{2}$ para o sistema contínuo?

---

### Custo Garantido $\mathcal{H}_{2}$: Caso Discreto

#### Teorema 12 (Gramiano de Observabilidade)
Se existirem $P(\alpha) = P^{\top}(\alpha) > 0$, $X > 0$ e $\mu > 0$ tais que:
$$\mu^{2} \ge \text{Tr}(X)$$
$$X - B^{\top}(\alpha)P(\alpha)B(\alpha) > 0$$
$$A^{\top}(\alpha)P(\alpha)A(\alpha) - P(\alpha) + C^{\top}(\alpha)C(\alpha) < 0$$
$\forall (A, B, C)(\alpha) \in \mathcal{D}$, então $\mu$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{2}$ do sistema discreto.

#### Teorema 13 (Gramiano de Controlabilidade)
Se existirem $W(\alpha) = W^{\top}(\alpha) > 0$, $X > 0$ e $\mu > 0$ tais que:
$$\mu^{2} \ge \text{Tr}(X)$$
$$X - C(\alpha)W(\alpha)C^{\top}(\alpha) > 0$$
$$A(\alpha)W(\alpha)A^{\top}(\alpha) - W(\alpha) + B(\alpha)B^{\top}(\alpha) < 0$$
$\forall (A, B, C)(\alpha) \in \mathcal{D}$, então $\mu$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{2}$ do sistema discreto.

> **Nota:** Particularmente, para sistemas discretos, não é necessário impor $D(\alpha) = 0$ para que a norma $\mathcal{H}_{2}$ seja finita. Entretanto, caso $D(\alpha) \ne 0$, o valor do custo garantido é acrescido de $\sqrt{\text{Tr}(D^{\top}(\alpha)D(\alpha))}$ (no slide indicado como $\sqrt{D^{\top}(\alpha)D(\alpha)}$).

#### Condições Finitas (Estabilidade Quadrática): Caso Discreto

##### Teorema 14 (Gramiano de Observabilidade)
Se existirem $P = P^{\top} > 0$, $X > 0$ e $\mu > 0$ tais que:
$$\mu^{2} \ge \text{Tr}(X)$$
$$\begin{bmatrix} X & B_{i}^{\top}P \\ PB_{i} & P \end{bmatrix} > 0$$
$$\begin{bmatrix} -P & A_{i}^{\top}P & C_{i}^{\top} \\ PA_{i} & -P & 0 \\ C_{i} & 0 & -I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
então $\mu$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{2}$ do sistema discreto.

##### Teorema 15 (Gramiano de Controlabilidade)
Se existirem $W = W^{\top} > 0$, $X > 0$ e $\mu > 0$ tais que:
$$\mu^{2} \ge \text{Tr}(X)$$
$$\begin{bmatrix} X & C_{i}W \\ WC_{i}^{\top} & W \end{bmatrix} > 0$$
$$\begin{bmatrix} -W & A_{i}W & B_{i} \\ WA_{i}^{\top} & -W & 0 \\ B_{i}^{\top} & 0 & -I \end{bmatrix} < 0, \quad \forall i = 1, \dots, N$$
então $\mu$ é um limitante superior (custo garantido) para a norma $\mathcal{H}_{2}$ do sistema discreto.

> **Questão:** Adotando uma estrutura afim para o funcional de Lyapunov, isto é, $P(\alpha) = \sum_{i=1}^{N}\alpha_{i}P_{i}$, qual seria um conjunto de condições finitas que, caso verificadas, garantiriam um custo garantido $\mathcal{H}_{2}$ para o sistema discreto?