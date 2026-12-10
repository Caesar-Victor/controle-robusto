# Sistemas Variantes no Tempo
**Prof. Luciano Frezzato**  
Escola Politécnica — Universidade de São Paulo[cite: 235]

---

## 1. Sistemas Lineares Contínuos Variantes no Tempo

Considere o sistema linear contínuo no tempo:
$$\dot{x}(t) = A(\alpha(t))x(t) \qquad (1)$$
em que $x(t) \in \mathbb{R}^{n_{x}}$ é o vetor de estados e $\alpha(t) \in \Lambda_{N}$ é o vetor de parâmetros variantes no tempo pertencente ao simplex unitário[cite: 237]. A matriz dinâmica pertence ao politopo:
$$\mathcal{H} = \left\{ A(\alpha(t)) = \sum_{i=1}^{N}\alpha_{i}(t)A_{i}, \quad \alpha(t) \in \Lambda_{N} \right\} \qquad (2)$$
com matrizes vértice $A_{i} \in \mathbb{R}^{n_{x} \times n_{x}}$ conhecidas[cite: 237].

### Estabilidade de Lyapunov

#### Teorema 1 (Lyapunov)
A origem $\overline{x} = 0$ do sistema (1) é um ponto de equilíbrio assintoticamente estável para todo $\alpha(t) \in \Lambda_{N}$ se existir uma matriz simétrica $P(\alpha(t)) > 0$ dependente de parâmetros e de classe $\mathcal{C}^{1}$ que verifique:
$$A(\alpha(t))^{\top}P(\alpha(t)) + P(\alpha(t))A(\alpha(t)) + \dot{P}(\alpha(t)) < 0 \qquad (3)$$
para todo $\alpha(t) \in \Lambda_{N}$[cite: 238].

* **Taxa de variação arbitrária ($\dot{\alpha}(t)$ desconhecido):** Não é possível utilizar matrizes de Lyapunov dependentes de parâmetros. Recorre-se à **estabilidade quadrática** ($P(\alpha(t)) = P$ constante) ou a alternativas como funções de Lyapunov polinomiais (SOS) ou quadráticas por partes (*piecewise*).
* **Taxa de variação conhecida ($\dot{\alpha}(t)$ limitado):** Viabiliza o uso de $P(\alpha(t)) = \sum_{i=1}^{N}\alpha_{i}(t)P_{i}$, cuja derivada é $\dot{P}(\alpha(t)) = \sum_{i=1}^{N}\dot{\alpha}_{i}(t)P_{i}$[cite: 239, 240].

### Sistemas com Taxas de Variação Limitadas

Suponha limitantes conhecidos para as derivadas dos parâmetros[cite: 241]:
$$\underline{b}_{i} \le \dot{\alpha}_{i}(t) \le \overline{b}_{i}, \quad \overline{b}_{i} > \underline{b}_{i}, \quad 0 \in [\underline{b}_{i}, \overline{b}_{i}], \quad \forall t \ge 0 \qquad (4)$$
Como $\sum_{i=1}^{N}\alpha_{i}(t) = 1$, derivando em relação ao tempo obtém-se[cite: 241]:
$$\sum_{i=1}^{N}\dot{\alpha}_{i}(t) = 0 \qquad (5)$$

A interseção do hipercubo (4) com o hiperplano (5) define uma região politópica convexa cujos vértices $h^{1}, \dots, h^{M}$ (com $\sum_{i=1}^{N}h_{i}^{j} = 0$) podem ser obtidos por enumeração de vértices (ex.: função `Polyhedron` do *Multi-Parametric Toolbox* — MPT) na forma padrão $\mathbb{A}\dot{\alpha} \le \mathbb{b}$ e $\mathbb{A}_{e}\dot{\alpha} = \mathbb{b}_{e}$[cite: 241, 242, 248]:
$$\mathbb{A} = I_{N} \otimes \begin{bmatrix} 1 \\ -1 \end{bmatrix}, \quad \mathbb{b} = \begin{bmatrix} \overline{b}_{1} \\ -\underline{b}_{1} \\ \vdots \\ \overline{b}_{N} \\ -\underline{b}_{N} \end{bmatrix}, \quad \mathbb{A}_{e} = \mathbf{1}_{1 \times N}, \quad \mathbb{b}_{e} = 0$$
Assim, $\dot{\alpha}(t)$ pertence ao envoltório convexo[cite: 248]:
$$\dot{\alpha}(t) = \sum_{j=1}^{M}\beta_{j}h^{j}, \quad \beta \in \Lambda_{M}$$
e a derivada da matriz de Lyapunov torna-se linear em $\beta$ e independente de $\alpha(t)$[cite: 250]:
$$\dot{P}(\alpha(t)) = \sum_{i=1}^{N}\sum_{j=1}^{M}\beta_{j}h_{i}^{j}P_{i}$$

#### Teorema 2 (Condições Suficientes via LMIs)
Se existirem matrizes simétricas $0 < P_{i} \in \mathbb{R}^{n_{x} \times n_{x}}$, $i = 1, \dots, N$, tais que[cite: 251]:
$$A_{i}^{\top}P_{i} + P_{i}A_{i} + \sum_{l=1}^{N}h_{l}^{j}P_{l} < 0, \quad i = 1, \dots, N, \; j = 1, \dots, M$$
$$A_{i}^{\top}P_{k} + P_{k}A_{i} + A_{k}^{\top}P_{i} + P_{i}A_{k} + 2\sum_{l=1}^{N}h_{l}^{j}P_{l} < 0, \quad i = 1, \dots, N-1, \; k = i+1, \dots, N, \; j = 1, \dots, M$$
então $V(x, \alpha(t)) = x^{\top}P(\alpha(t))x$ certifica a estabilidade robusta do sistema (1) para todo $\alpha(t) \in \Lambda_{N}$ e $\dot{\alpha}(t)$ no politopo definido por $\{h^{1}, \dots, h^{M}\}$[cite: 251]. *(Observação: resultados menos conservadores podem ser obtidos com dependência polinomial de grau arbitrário em $P(\alpha(t))$ e relaxações de Pólya[cite: 255].)*

---

## 2. Sistemas Lineares Discretos Variantes no Tempo

Considere o sistema linear discreto no tempo:
$$x(k+1) = A(\alpha(k))x(k) \qquad (6)$$
com $A(\alpha(k)) = \sum_{i=1}^{N}\alpha_{i}(k)A_{i}$ e $\alpha(k) \in \Lambda_{N}$[cite: 256].

### Teorema 3 (Lyapunov Discreto)
A origem $\overline{x} = 0$ do sistema (6) é assintoticamente estável para todo $\alpha(k) \in \Lambda_{N}$ se existir uma matriz simétrica $P(\alpha(k)) > 0$ tal que:
$$\begin{bmatrix} -P(\alpha(k)) & A(\alpha(k))^{\top}P(\alpha(k+1)) \\ P(\alpha(k+1))A(\alpha(k)) & -P(\alpha(k+1)) \end{bmatrix} < 0 \qquad (8)$$
para todo $\alpha(k) \in \Lambda_{N}$[cite: 257].

---

### Caso 1: Taxas de Variação Arbitrárias

Quando $\alpha(k+1) = \beta(k) \in \Lambda_{N}$ não possui restrição em relação a $\alpha(k)$[cite: 259]:

#### Teorema 4 (Daafouz & Bernussou, 2001)
Se existirem matrizes simétricas definidas positivas $P_{i} \in \mathbb{R}^{n_{x} \times n_{x}}$ tais que:
$$\begin{bmatrix} P_{i} & A_{i}^{\top}P_{j} \\ P_{j}A_{i} & P_{j} \end{bmatrix} > 0, \quad \forall i, j = 1, \dots, N$$
então o sistema (6) é robustamente assintoticamente estável[cite: 259]. *(Nota: estruturas polinomiais de grau $g > 1$ apenas em $\alpha(k)$ não reduzem o conservadorismo deste teste[cite: 261].)*

#### Teorema 5 (J.-W. Lee, 2006 — Dependência Multi-afim / Caminho)
Utilizando $P(\alpha(k), \alpha(k+1)) = \sum_{i=1}^{N}\sum_{j=1}^{N}\alpha_{i}(k)\alpha_{j}(k+1)P_{ij}$, se existirem matrizes simétricas definidas positivas $P_{ij} \in \mathbb{R}^{n_{x} \times n_{x}}$ tais que:
$$\begin{bmatrix} P_{ij} & A_{i}^{\top}P_{jl} \\ P_{jl}A_{i} & P_{jl} \end{bmatrix} > 0, \quad \forall i, j, l = 1, \dots, N$$
então o sistema (6) é robustamente assintoticamente estável (condição estritamente menos conservadora que o Teorema 4, generalizável para $M$ instantes de tempo)[cite: 261, 262, 263, 265].

---

### Caso 2: Taxas de Variação Limitadas ($\Delta\alpha_{i}(k) = \alpha_{i}(k+1) - \alpha_{i}(k)$)

No caso discreto, os incrementos satisfazem $\sum_{i=1}^{N}\Delta\alpha_{i}(k) = 0$ e $-1 \le \underline{b}_{i} \le \Delta\alpha_{i}(k) \le \overline{b}_{i} \le 1$, além da restrição de permanência no simplex $0 \le \alpha_{i}(k) + \Delta\alpha_{i}(k) \le 1$[cite: 266, 268]. Como o intervalo factível de $\Delta\alpha_{i}(k)$ depende do valor atual $\alpha_{i}(k)$, modela-se o espaço aumentado $(\alpha, \Delta\alpha) \in \mathbb{R}^{2N}$ conjuntamente como um politopo $\Gamma$[cite: 268, 271].

#### Modelagem no Espaço Aumentado $\Gamma$
O vetor $x = \begin{bmatrix} \alpha_{1} & \cdots & \alpha_{N} & \Delta\alpha_{1} & \cdots & \Delta\alpha_{N} \end{bmatrix}^{\top}$ é limitado por $\mathbb{A}x \le \mathbb{b}$ e $\mathbb{A}_{e}x = \mathbb{b}_{e}$[cite: 270]:
$$\mathbb{A} = \begin{bmatrix} \text{diag}\left(I_{N} \otimes \begin{bmatrix} 1 \\ -1 \end{bmatrix}, \; I_{N} \otimes \begin{bmatrix} 1 \\ -1 \end{bmatrix}\right) \\ I_{N} \otimes \begin{bmatrix} 1 \\ -1 \end{bmatrix} \quad I_{N} \otimes \begin{bmatrix} 1 \\ -1 \end{bmatrix} \end{bmatrix}, \quad \mathbb{b} = \begin{bmatrix} \mathbf{1}_{N} \otimes \begin{bmatrix} 1 \\ 0 \end{bmatrix} \\ \underline{\overline{b}} \\ \mathbf{1}_{N} \otimes \begin{bmatrix} 1 \\ 0 \end{bmatrix} \end{bmatrix}, \quad \mathbb{A}_{e} = \begin{bmatrix} \mathbf{1}_{1 \times N} & 0_{1 \times N} \\ 0_{1 \times N} & \mathbf{1}_{1 \times N} \end{bmatrix}, \quad \mathbb{b}_{e} = \begin{bmatrix} 1 \\ 0 \end{bmatrix}$$

Enumerando os $M$ vértices $h^{j} = \begin{bmatrix} f_{j}^{\top} & g_{j}^{\top} \end{bmatrix}^{\top} \in \mathbb{R}^{2N}$ de $\Gamma$, realiza-se a transformação linear (*lifting*) para o simplex $\gamma \in \Lambda_{M}$[cite: 271, 272, 273, 274]:
$$\begin{bmatrix} \alpha \\ \Delta\alpha \end{bmatrix} = H\gamma = \begin{bmatrix} h^{1} & \cdots & h^{M} \end{bmatrix}\gamma \implies \alpha = \sum_{j=1}^{M}f_{j}\gamma_{j}, \quad \Delta\alpha = \sum_{j=1}^{M}g_{j}\gamma_{j}$$

#### Procedimento de Análise no Espaço $\Gamma$
1. Reescrevem-se $A(\alpha(k))$, $P(\alpha(k))$ e $P(\alpha(k) + \Delta\alpha(k))$ em função de $\gamma \in \Lambda_{M}$, obtendo as matrizes politópicas $\overline{A}(\gamma)$, $\overline{P}(\gamma)$ e $\tilde{P}(\gamma)$[cite: 274, 278].
2. Aplicam-se relaxações polinomiais (homogeneização dos termos / relaxações de Pólya) à desigualdade matricial dependente de parâmetros[cite: 275, 279, 280]:
   $$\begin{bmatrix} \overline{P}(\gamma) & \overline{A}(\gamma)^{\top}\tilde{P}(\gamma) \\ \tilde{P}(\gamma)\overline{A}(\gamma) & \tilde{P}(\gamma) \end{bmatrix} > 0, \quad \forall \gamma \in \Lambda_{M}$$
   para obter um conjunto finito de LMIs cuja factibilidade certifica a estabilidade robusta para todo $(\alpha(k), \Delta\alpha(k)) \in \Gamma$[cite: 279, 280].