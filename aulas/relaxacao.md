# Relaxações LMIs
**Prof. Luciano Frezzato**  
Escola Politécnica — Universidade de São Paulo

---

## 1. Introdução

* Ao impor uma estrutura particular para a matriz de Lyapunov, perde-se a necessidade das condições LMIs.
* Condições de análise menos conservadoras podem ser obtidas com estruturas mais gerais (e mais complexas!) para a matriz de Lyapunov.
* **Questão:** É possível obter condições mais relaxadas sem a necessidade de aumentar a complexidade de estrutura da matriz de Lyapunov?

---

## 2. Lema de Finsler

Considere um sistema linear invariante no tempo dado por:
$$\dot{x} = A(\alpha)x, \quad A(\alpha) = \sum_{i=1}^{N}\alpha_{i}A_{i}, \quad \alpha \in \Lambda_{N} \qquad (1)$$

Utilizando o funcional de Lyapunov $V(x) = x^{\top}P(\alpha)x > 0$ e definindo:
$$\xi = \begin{bmatrix} x \\ \dot{x} \end{bmatrix}, \quad \mathcal{Q}(\alpha) = \begin{bmatrix} 0 & P(\alpha) \\ P(\alpha) & 0 \end{bmatrix}, \quad \mathcal{B}^{\perp}(\alpha) = \begin{bmatrix} I \\ A(\alpha) \end{bmatrix}, \quad \mathcal{B}(\alpha) = \begin{bmatrix} A(\alpha) & -I \end{bmatrix}$$

Têm-se as seguintes condições equivalentes:

1. $\exists P(\alpha) = P^{\top}(\alpha) > 0$ tal que:
   $$\begin{bmatrix} x \\ \dot{x} \end{bmatrix}^{\top} \begin{bmatrix} 0 & P(\alpha) \\ P(\alpha) & 0 \end{bmatrix} \begin{bmatrix} x \\ \dot{x} \end{bmatrix} < 0, \quad \forall \xi \ne 0 : \begin{bmatrix} A(\alpha) & -I \end{bmatrix} \xi = 0$$

2. $\exists P(\alpha) = P^{\top}(\alpha) > 0$ tal que:
   $$\begin{bmatrix} I \\ A(\alpha) \end{bmatrix}^{\top} \begin{bmatrix} 0 & P(\alpha) \\ P(\alpha) & 0 \end{bmatrix} \begin{bmatrix} I \\ A(\alpha) \end{bmatrix} < 0 \iff A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) < 0$$

3. $\exists \mu(\alpha) \in \mathbb{R}$, $P(\alpha) = P^{\top}(\alpha) > 0$ tais que:
   $$\begin{bmatrix} -\mu(\alpha)A^{\top}(\alpha)A(\alpha) & \mu(\alpha)A^{\top}(\alpha) + P(\alpha) \\ \mu(\alpha)A(\alpha) + P(\alpha) & -\mu(\alpha)I \end{bmatrix} < 0$$

4. $\exists \mathcal{X}(\alpha) \in \mathbb{R}^{2n \times n}$, $P(\alpha) = P^{\top}(\alpha) > 0$ tais que:
   $$\begin{bmatrix} 0 & P(\alpha) \\ P(\alpha) & 0 \end{bmatrix} + \mathcal{X}(\alpha)\begin{bmatrix} A(\alpha) & -I \end{bmatrix} + \begin{bmatrix} A^{\top}(\alpha) \\ -I \end{bmatrix}\mathcal{X}^{\top}(\alpha) < 0$$
   Definindo as partições $X_{1}(\alpha) \in \mathbb{R}^{n \times n}$ e $X_{2}(\alpha) \in \mathbb{R}^{n \times n}$ tais que $\mathcal{X}(\alpha) = \begin{bmatrix} X_{1}(\alpha) \\ X_{2}(\alpha) \end{bmatrix}$, então a condição (4) pode ser reescrita como:
   $$\begin{bmatrix} X_{1}(\alpha)A(\alpha) + A^{\top}(\alpha)X_{1}^{\top}(\alpha) & P(\alpha) - X_{1}(\alpha) + A^{\top}(\alpha)X_{2}^{\top}(\alpha) \\ P(\alpha) - X_{1}^{\top}(\alpha) + X_{2}(\alpha)A(\alpha) & -X_{2}(\alpha) - X_{2}^{\top}(\alpha) \end{bmatrix} < 0$$

### Comentários sobre o Lema de Finsler
* Note que a matriz $P(\alpha)$ aparece isolada (não multiplica outras matrizes dependentes de $\alpha$) nas condições (3) e (4). Essa é uma vantagem explorada em condições de síntese.
* Os parâmetros $\mu(\alpha)$, $X_{1}(\alpha)$ e $X_{2}(\alpha)$ são chamados de **variáveis de folga** (*slack variables*).
* Por serem variáveis extras introduzidas pelo Lema de Finsler, podem ser escolhidas com alguma estrutura sem aumentar o conservadorismo das condições.
* Em geral, o conservadorismo de condições obtidas a partir de (3) e, sobretudo, (4) é menor ou igual à condição equivalente que utiliza somente a matriz $P(\alpha)$.

### Condições Finitas via Lema de Finsler

Uma primeira opção para obter LMIs finitas a partir da condição (4) é supor que as variáveis de folga são constantes, isto é, $X_{1}(\alpha) = X_{1}$ e $X_{2}(\alpha) = X_{2}$.

#### Lema 1
Se existirem matrizes $P_{i} = P_{i}^{\top} > 0$, $i = 1, \dots, N$, e matrizes $X_{1}$ e $X_{2}$ tais que:
$$\begin{bmatrix} X_{1}A_{i} + A_{i}^{\top}X_{1}^{\top} & * \\ P_{i} - X_{1}^{\top} + X_{2}A_{i} & -X_{2} - X_{2}^{\top} \end{bmatrix} < 0, \quad i = 1, \dots, N$$
então o sistema (1) é assintoticamente estável para todo $\alpha \in \Lambda_{N}$.

* **Prova:** Multiplicando as condições por $\alpha_{i}$ e somando de $i=1$ até $N$, tem-se:
  $$\begin{bmatrix} X_{1}A(\alpha) + A^{\top}(\alpha)X_{1}^{\top} & * \\ P(\alpha) - X_{1}^{\top} + X_{2}A(\alpha) & -X_{2} - X_{2}^{\top} \end{bmatrix} < 0$$
  pois $\sum_{i=1}^{N}\alpha_{i}X_{1} = X_{1}$. Ademais, multiplicando a condição acima à esquerda por $\begin{bmatrix} I & A^{\top}(\alpha) \end{bmatrix}$ e à direita pelo transposto, chega-se a:
  $$\begin{bmatrix} I \\ A(\alpha) \end{bmatrix}^{\top} \begin{bmatrix} X_{1}A(\alpha) + A^{\top}(\alpha)X_{1}^{\top} & * \\ P(\alpha) - X_{1}^{\top} + X_{2}A(\alpha) & -X_{2} - X_{2}^{\top} \end{bmatrix} \begin{bmatrix} I \\ A(\alpha) \end{bmatrix} = A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) < 0$$

Uma segunda alternativa é adotar uma estrutura politópica para as matrizes de folga, reduzindo o conservadorismo das condições.

#### Lema 2
Seja:
$$\Upsilon_{ij} = \begin{bmatrix} X_{1j}A_{i} + A_{i}^{\top}X_{1j}^{\top} & * \\ P_{i} - X_{1j}^{\top} + X_{2j}A_{i} & -X_{2j} - X_{2j}^{\top} \end{bmatrix}$$
Se existirem matrizes $P_{i} = P_{i}^{\top} > 0$, $X_{1i}$ e $X_{2i}$, $i = 1, \dots, N$, tais que:
$$\Upsilon_{ii} < 0, \quad i = 1, \dots, N$$
$$\Upsilon_{ij} + \Upsilon_{ji} < 0, \quad 1 \le i < j \le N$$
então o sistema (1) é assintoticamente estável para todo $\alpha \in \Lambda_{N}$.

---

## 3. Abordagens Alternativas

### Polinômios Quadráticos
Uma estratégia diferente é supor $P(\alpha)$ afim e trabalhar diretamente com a expressão $A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) < 0$.

#### Lema 3
Se existirem matrizes $P_{i} = P_{i}^{\top} > 0$, $i = 1, \dots, N$, tais que:
$$A_{i}^{\top}P_{i} + P_{i}A_{i} < -I, \quad i = 1, \dots, N$$
$$A_{i}^{\top}P_{j} + P_{j}A_{i} + A_{j}^{\top}P_{i} + P_{i}A_{j} < \frac{2}{N-1}I, \quad 1 \le i < j \le N$$
então o sistema (1) é assintoticamente estável para todo $\alpha \in \Lambda_{N}$.

* **Prova:** Multiplique a primeira desigualdade por $\alpha_{i}^{2}$, a segunda por $\alpha_{i}\alpha_{j}$ e some para todo $i, j = 1, \dots, N$, obtendo:
  $$\sum_{i=1}^{N}\alpha_{i}^{2}(A_{i}^{\top}P_{i} + P_{i}A_{i}) + \sum_{i=1}^{N-1}\sum_{j=i+1}^{N}\alpha_{i}\alpha_{j}(A_{i}^{\top}P_{j} + P_{j}A_{i} + A_{j}^{\top}P_{i} + P_{i}A_{j}) < -\left(\sum_{i=1}^{N}\alpha_{i}^{2} - \sum_{i=1}^{N-1}\sum_{j=i+1}^{N}\alpha_{i}\alpha_{j}\frac{2}{N-1}\right) \le 0$$
  pois:
  $$(N-1)\sum_{i=1}^{N}\alpha_{i}^{2} - \sum_{i=1}^{N-1}\sum_{j=i+1}^{N}2\alpha_{i}\alpha_{j} = \sum_{i=1}^{N-1}\sum_{j=i+1}^{N}(\alpha_{i} - \alpha_{j})^{2} \ge 0$$
  Assim, $A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) < 0, \; \forall \alpha \in \Lambda_{N}$.

#### Homogeneidade
Do ponto de vista numérico, pode-se multiplicar as condições anteriores por $\epsilon > 0$:
$$A_{i}^{\top}P_{i} + P_{i}A_{i} < -\epsilon I$$
$$A_{i}^{\top}P_{j} + P_{j}A_{i} + A_{j}^{\top}P_{i} + P_{i}A_{j} < \epsilon\frac{2}{N-1}I$$
Fazendo $\epsilon \rightarrow 0$, tem-se que as condições são equivalentes às condições padrão de estabilidade afim ($< 0$).

### "Variáveis do Lado Direito"
Uma forma alternativa consiste em incluir variáveis de folga do lado direito das desigualdades e impor que essas variáveis sejam negativas, explorando a estrutura da forma quadrática nas variáveis de folga:
$$X(\alpha) = (\alpha \otimes I)^{\top} X (\alpha \otimes I) = \begin{bmatrix} \alpha_{1}I \\ \alpha_{2}I \\ \vdots \\ \alpha_{N}I \end{bmatrix}^{\top} \begin{bmatrix} X_{11} & X_{21}^{\top} & \cdots & X_{N1}^{\top} \\ X_{21} & X_{22} & \cdots & X_{N2}^{\top} \\ \vdots & \vdots & \ddots & \vdots \\ X_{N1} & X_{N2} & \cdots & X_{NN} \end{bmatrix} \begin{bmatrix} \alpha_{1}I \\ \alpha_{2}I \\ \vdots \\ \alpha_{N}I \end{bmatrix}$$
sendo $X_{ij}$ variáveis extras. Desse modo, impõe-se a condição:
$$A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) \le X(\alpha) < 0$$
onde $X(\alpha)$ é um polinômio majorante de $A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha)$.

#### Lema 4
Se existirem matrizes $P_{i} = P_{i}^{\top} > 0$ e $X_{ij}$, $i, j = 1, \dots, N$, tais que:
$$A_{i}^{\top}P_{i} + P_{i}A_{i} < X_{ii}, \quad i = 1, \dots, N$$
$$A_{i}^{\top}P_{j} + P_{j}A_{i} + A_{j}^{\top}P_{i} + P_{i}A_{j} < X_{ij} + X_{ij}^{\top}, \quad 1 \le j < i \le N$$
$$\begin{bmatrix} X_{11} & X_{21}^{\top} & \cdots & X_{N1}^{\top} \\ X_{21} & X_{22} & \cdots & X_{N2}^{\top} \\ \vdots & \vdots & \ddots & \vdots \\ X_{N1} & X_{N2} & \cdots & X_{NN} \end{bmatrix} < 0$$
então o sistema (1) é assintoticamente estável para todo $\alpha \in \Lambda_{N}$.

---

## 4. Polinômios Positivos

### LMIs Polinomiais

#### Propriedade
$\forall \alpha \in \Omega_{N}$, $\exists x \in \mathbb{R}^{p}$ tal que:
$$G(x, \alpha) \triangleq G_{0}(\alpha) + x_{1}G_{1}(\alpha) + \cdots + x_{p}G_{p}(\alpha) > 0$$
sendo $\Omega_{N}$ um subconjunto compacto do $\mathbb{R}^{N}$ e $G_{0}(\cdot), G_{1}(\cdot), \dots, G_{p}(\cdot)$ mapeamentos definidos em $\Omega_{N}$, assumindo valores no conjunto das matrizes simétricas $\mathbb{R}^{n \times n}$.

#### Teorema 5 (P.-A. Bliman, 2004, *Systems & Control Letters*)
Suponha que $G_{i}(\cdot)$, $i = 1, \dots, p$, sejam contínuas. Se para todo $\alpha \in \Omega_{N}$ existe $x(\alpha) \in \mathbb{R}^{p}$ tal que $G(x(\alpha), \alpha) > 0$, então existe uma função polinomial $x^{*}(\alpha) : \Omega_{N} \rightarrow \mathbb{R}^{p}$ tal que, para todo $\alpha \in \Omega_{N}$, $G(x^{*}(\alpha), \alpha) > 0$.

* A implicação direta do Teorema 5 é a existência de uma solução polinomial para LMIs com dependência paramétrica (por exemplo, $A^{\top}(\alpha)P(\alpha) + P(\alpha)A(\alpha) < 0$), que pode ser buscada sem perda de generalidade.
* Se $\Omega_{N} = \Lambda_{N}$, então $x^{*}(\alpha)$ pode ser restrito à classe de polinômios homogêneos de grau arbitrário.

#### Definição 6 (Polinômios Homogêneos)
Um polinômio é dito homogêneo se todos os seus monômios tiverem o mesmo grau. Por exemplo, $x^{3} + x^{2}z + yz^{2} + xyz$ é um polinômio homogêneo de grau 3.

### Teorema de Pólya

#### Teorema 7 (Pólya)
Seja $f(\alpha) \triangleq f(\alpha_{1}, \alpha_{2}, \dots, \alpha_{N})$ um polinômio homogêneo escalar que é positivo (negativo) para todo $\alpha \in \Lambda_{N}$. Então, para um $d$ suficientemente grande, o polinômio resultante do produto:
$$\left(\sum_{i=1}^{N}\alpha_{i}\right)^{d} f(\alpha)$$
tem todos os coeficientes estritamente positivos (negativos).

* O Teorema de Pólya fornece uma técnica necessária e suficiente para garantir que a positividade (negatividade) individual de cada monômio assegure que o polinômio, como um todo, seja positivo (negativo).
* O procedimento é de natureza "semi-decidível": sempre que o polinômio for positivo, o algoritmo convergirá em um número finito de passos ($d$ suficientemente grande).
* A princípio, o valor de $d$ não é conhecido (limitantes superiores exigem o mínimo global do polinômio, problema NP-completo para grau $\ge 2$) e há um crescimento combinatorial do número de monômios com o aumento de $d$.

#### Exemplo
Considere o polinômio homogêneo em $\Lambda_{N}$:
$$f(\alpha) = \alpha_{1}^{2} - (2-\delta)\alpha_{1}\alpha_{2} + \alpha_{2}^{2}$$
cujo mínimo global é $f^{*}(\alpha) = \frac{\delta}{4}$.

* **Caso $\delta = 1$:** $f(\alpha) = \alpha_{1}^{2} - \alpha_{1}\alpha_{2} + \alpha_{2}^{2}$. Aplicando o Teorema de Pólya com $d=1$:
  $$(\alpha_{1} + \alpha_{2})(\alpha_{1}^{2} - \alpha_{1}\alpha_{2} + \alpha_{2}^{2}) = \alpha_{1}^{3} + \alpha_{2}^{3}$$
  que possui todos os coeficientes positivos.

* **Caso $\delta = \frac{1}{2}$:** $f(\alpha) = \alpha_{1}^{2} - \frac{3}{2}\alpha_{1}\alpha_{2} + \alpha_{2}^{2}$. Aplicando o Teorema de Pólya sucessivamente:
  $$(\alpha_{1}+\alpha_{2})f(\alpha) = \alpha_{1}^{3} - \frac{1}{2}\alpha_{1}^{2}\alpha_{2} - \frac{1}{2}\alpha_{1}\alpha_{2}^{2} + \alpha_{2}^{3}$$
  $$(\alpha_{1}+\alpha_{2})^{2}f(\alpha) = \alpha_{1}^{4} + \frac{1}{2}\alpha_{1}^{3}\alpha_{2} - \alpha_{1}^{2}\alpha_{2}^{2} + \frac{1}{2}\alpha_{1}\alpha_{2}^{3} + \alpha_{2}^{4}$$
  $$(\alpha_{1}+\alpha_{2})^{3}f(\alpha) = \alpha_{1}^{5} + \frac{3}{2}\alpha_{1}^{4}\alpha_{2} - \frac{1}{2}\alpha_{1}^{3}\alpha_{2}^{2} - \frac{1}{2}\alpha_{1}^{2}\alpha_{2}^{3} + \frac{3}{2}\alpha_{1}\alpha_{2}^{4} + \alpha_{2}^{5}$$
  $$(\alpha_{1}+\alpha_{2})^{4}f(\alpha) = \alpha_{1}^{6} + \frac{5}{2}\alpha_{1}^{5}\alpha_{2} + \alpha_{1}^{4}\alpha_{2}^{2} - \alpha_{1}^{3}\alpha_{2}^{3} + \alpha_{1}^{2}\alpha_{2}^{4} + \frac{5}{2}\alpha_{1}\alpha_{2}^{5} + \alpha_{2}^{6}$$
  $$(\alpha_{1}+\alpha_{2})^{5}f(\alpha) = \alpha_{1}^{7} + \frac{7}{2}\alpha_{1}^{6}\alpha_{2} + \frac{7}{2}\alpha_{1}^{5}\alpha_{2}^{2} + \frac{7}{2}\alpha_{1}^{2}\alpha_{2}^{5} + \frac{7}{2}\alpha_{1}\alpha_{2}^{6} + \alpha_{2}^{7}$$
  Quanto mais próximo de zero estiver o mínimo global do polinômio, maior será o valor de $d$ necessário para gerar o polinômio com todos os coeficientes positivos.

### Aplicações em Teoria de Controle
Considere um sistema politópico com $N=2$ vértices, $A(\alpha) = \alpha_{1}A_{1} + \alpha_{2}A_{2}$, e uma matriz de Lyapunov afim $P(\alpha) = \alpha_{1}P_{1} + \alpha_{2}P_{2}$:
$$\alpha_{1}P_{1} + \alpha_{2}P_{2} > 0$$
$$\alpha_{1}^{2}\underbrace{(A_{1}^{\top}P_{1} + P_{1}A_{1})}_{T_{11}} + \alpha_{1}\alpha_{2}\underbrace{(A_{1}^{\top}P_{2} + P_{2}A_{1} + A_{2}^{\top}P_{1} + P_{1}A_{2})}_{T_{12}} + \alpha_{2}^{2}\underbrace{(A_{2}^{\top}P_{2} + P_{2}A_{2})}_{T_{22}} < 0$$

Aplicando o Teorema de Pólya à segunda condição, $(\alpha_{1} + \alpha_{2})^{d}(\alpha_{1}^{2}T_{11} + \alpha_{1}\alpha_{2}T_{12} + \alpha_{2}^{2}T_{22}) < 0$:
* **$d = 1$:** $T_{11} < 0$, $T_{11} + T_{12} < 0$, $T_{12} + T_{22} < 0$, $T_{22} < 0$
* **$d = 2$:** $T_{11} < 0$, $2T_{11} + T_{12} < 0$, $T_{11} + T_{12} + T_{22} < 0$, $T_{12} + 2T_{22} < 0$, $T_{22} < 0$
* **$d = 3$:** $T_{11} < 0$, $3T_{11} + T_{12} < 0$, $3T_{11} + 2T_{12} + T_{22} < 0$, $T_{11} + 2T_{12} + 3T_{22} < 0$, $T_{12} + 3T_{22} < 0$, $T_{22} < 0$

> **Propriedade:** Se as LMIs são verificadas para um dado $\overline{d}$, então as LMIs geradas com $d = \overline{d} + n$, $n \ge 1$, também serão verificadas, pois são combinações positivas das LMIs geradas com $d = \overline{d}$.

#### Exemplo (Sistema Discreto)
Considere o sistema politópico discreto $x_{k+1} = A(\alpha)x_{k}$:
$$A(\alpha) = \alpha_{1}\begin{bmatrix} 0.4041 & 1.4504 \\ 0.0368 & 0.4325 \end{bmatrix} + \alpha_{2}\begin{bmatrix} -0.1177 & -0.2375 \\ 1.7534 & -0.0484 \end{bmatrix}$$
Deseja-se determinar $P_{1} > 0$ e $P_{2} > 0$ tais que $P(\alpha) = \alpha_{1}P_{1} + \alpha_{2}P_{2} > 0$ e:
$$(\alpha_{1} + \alpha_{2})^{d}\left(A^{\top}(\alpha)P(\alpha)A(\alpha) - P(\alpha)\right) < 0$$
* Para um dado valor de $d$, o segundo polinômio é expandido e cada coeficiente matricial acrescenta uma restrição LMI (o grau do polinômio é $d+3$).
* Apenas com $d = 6$ o problema foi factibilizado, sendo os vértices da matriz afim de Lyapunov dados por:
  $$P(\alpha) = \alpha_{1}\begin{bmatrix} 0.0168 & -0.0156 \\ -0.0156 & 0.0650 \end{bmatrix} + \alpha_{2}\begin{bmatrix} 0.0547 & -0.0034 \\ -0.0034 & 0.0043 \end{bmatrix} \qquad (2)$$

---

## 5. Variáveis Polinomiais

### Matrizes Polinomiais (Oliveira e Peres, 2007, *IEEE TAC*)
Para adotar estruturas polinomiais homogêneas de grau $g$ arbitrário, indexam-se as variáveis matriciais pelos expoentes de seus respectivos monômios (formando uma $N$-upla $k = k_{1}k_{2}\cdots k_{N}$ tal que $k_{1} + k_{2} + \cdots + k_{N} = g$):

* **$N = 2, \; g = 3$:**
  $$P_{3}(\alpha) = \alpha_{1}^{3}P_{30} + \alpha_{1}^{2}\alpha_{2}P_{21} + \alpha_{1}\alpha_{2}^{2}P_{12} + \alpha_{2}^{3}P_{03}$$
* **$N = 3, \; g = 2$:**
  $$P_{2}(\alpha) = \alpha_{1}^{2}P_{200} + \alpha_{2}^{2}P_{020} + \alpha_{3}^{2}P_{002} + \alpha_{1}\alpha_{2}P_{110} + \alpha_{1}\alpha_{3}P_{101} + \alpha_{2}\alpha_{3}P_{011}$$
* **$N = 4, \; g = 1$:**
  $$P_{1}(\alpha) = \alpha_{1}P_{1000} + \alpha_{2}P_{0100} + \alpha_{3}P_{0010} + \alpha_{4}P_{0001}$$

Definindo o conjunto $\mathcal{K}(g, N)$ de todas as $N$-uplas soluções de $k_{1} + k_{2} + \cdots + k_{N} = g$ (por exemplo, $\mathcal{K}(4, 2) = \{40, 31, 22, 13, 04\}$), define-se a matriz polinomial homogênea:
$$P_{g}(\alpha) = \sum_{k \in \mathcal{K}(g, N)} \alpha_{1}^{k_{1}}\alpha_{2}^{k_{2}}\cdots\alpha_{N}^{k_{N}} P_{k}, \quad k = k_{1}k_{2}\cdots k_{N}$$

#### Teorema 8
O sistema (1) é assintoticamente estável se e somente se existir uma matriz polinomial homogênea simétrica $P_{g}(\alpha)$, um grau $g \ge 0$ e expoentes $d_{1} \ge 0$ e $d_{2} \ge 0$ suficientemente grandes tais que:
$$\left(\sum_{i=1}^{N}\alpha_{i}\right)^{d_{1}} P_{g}(\alpha) > 0$$
$$\left(\sum_{i=1}^{N}\alpha_{i}\right)^{d_{2}} \left(A^{\top}(\alpha)P_{g}(\alpha) + P_{g}(\alpha)A(\alpha)\right) < 0$$

#### Exemplo (Análise de $d$ em função de $\mu$ e $g$)
Para o sistema politópico discreto $x_{k+1} = A(\alpha)x_{k}$:
$$A(\alpha) = \mu\left(\alpha_{1}\begin{bmatrix} -0.05 & 0.97 \\ -1.00 & 0.01 \end{bmatrix} + \alpha_{2}\begin{bmatrix} -1.68 & -1.44 \\ 0.94 & 0.22 \end{bmatrix}\right)$$
empregando a condição:
$$\left(\sum_{i=1}^{N}\alpha_{i}\right)^{d} \begin{bmatrix} -P_{g}(\alpha) & A^{\top}(\alpha)P_{g}(\alpha) \\ P_{g}(\alpha)A(\alpha) & -P_{g}(\alpha) \end{bmatrix} < 0$$
ao avaliar o valor de $d$ necessário para certificar a estabilidade em função de $\mu$ para $g = 1, \dots, 4$:
* Para $g = 1$, não é possível certificar a estabilidade robusta do sistema para $\mu \approx 1$ (curva diverge verticalmente antes de $\mu = 1$).
* Com o aumento de $g$ ($g = 2, 3, 4$), reduz-se significativamente o grau $d$ de Pólya necessário, permitindo certificar a estabilidade até $\mu = 1$ (com $d=14$ para $g=2$, $d=8$ para $g=3$ e $d=6$ para $g=4$).

---

## 6. Comentários Finais

* Condições menos conservadoras podem ser obtidas introduzindo variáveis de folga com dependência polinomial às condições de análise (por exemplo, utilizando o Lema de Finsler).
* A metodologia pode ser estendida para custos garantidos $\mathcal{H}_{2}$ e $\mathcal{H}_{\infty}$ e problemas de síntese, podendo-se adotar graus distintos para as variáveis de folga e para as matrizes de Lyapunov.
* Maiores graus $g$ para as variáveis polinomiais requerem menores valores de $d$ para encontrar uma solução factível.
* O aumento de $d$ causa um incremento apenas na quantidade de linhas de LMIs (condições) a serem resolvidas. Por outro lado, o aumento de $g$ incrementa tanto a quantidade de linhas de LMIs quanto a quantidade de variáveis de decisão, podendo tornar-se rapidamente proibitivo computacionalmente.
* **Estratégia recomendada:** Adotar $d = 0$ e crescer $g$; para um valor de $g$ suficientemente grande, crescer também $d$ buscando relaxar as condições sem acrescentar mais variáveis.
* O interpretador **ROLMIP** (*Robust LMI Parser*) foi especificamente desenvolvido para automatizar a manipulação algébrica de produtos de polinômios homogêneos matriciais para graus arbitrários $g$ e $d$, utilizando a metodologia de Oliveira e Peres (2007) e estendendo-se também a parâmetros variantes no tempo.[cite: 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85]