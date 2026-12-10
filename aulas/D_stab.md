# $\mathcal{D}$-estabilidade
**Prof. Luciano Frezzato**  
Escola Politécnica — Universidade de São Paulo

---

## 1. Regiões no Plano Complexo

### Semiplano Deslocado ($\mathbb{H}_{\sigma}$) e Disco Centrado na Origem ($\mathbb{D}(0, r)$)

* **Semiplano esquerdo deslocado ($\text{Re}(s) < -\sigma$):**
  $$\text{Re}\{\lambda_{i}(A + \sigma I)\} < 0, \quad i = 1, \dots, n$$
  $$\iff \exists P = P^{\top} > 0 : (A + \sigma I)^{\top}P + P(A + \sigma I) < 0$$

* **Disco de raio $r$ centrado na origem ($|s| < r$):**
  $$|\lambda_{i}(A/r)| < 1, \quad i = 1, \dots, n$$
  $$\iff \exists P = P^{\top} > 0 : A^{\top}PA - r^{2}P < 0$$

#### Exemplo 1
Obtenha condições suficientes para o sistema $x(k+1) = (A_{i} + B_{i}K)x(k)$, $\forall i = 1, \dots, N$, em termos de LMIs, assegurando que todos os autovalores de $A_{i} + B_{i}K$ possuem valor absoluto estritamente menor do que $0,7$:

$$\begin{cases} P - \left(\frac{A_{i} + B_{i}K}{0,7}\right) P \left(\frac{A_{i} + B_{i}K}{0,7}\right)^{\top} > 0 \\ P > 0 \end{cases}$$

Aplicando complemento de Schur e mudança de variáveis ($Z = KP$), obtém-se a LMI:
$$\begin{bmatrix} 0,49P & A_{i}P + B_{i}Z \\ * & P \end{bmatrix} > 0, \quad \forall i = 1, \dots, N$$
com ganho recuperado por $K = ZP^{-1}$.

---

### Faixa Vertical ($\mathbb{H}_{\sigma,\beta}$) e Disco Deslocado ($\mathbb{D}(q, r)$)

#### $\mathbb{H}_{\sigma,\beta}$-estável (faixa $-\beta < \text{Re}(s) < -\sigma$)
A matriz $A \in \mathbb{R}^{n \times n}$ é $\mathbb{H}_{\sigma,\beta}$-estável se e somente se existir uma matriz $P \in \mathbb{S}^{n}$ satisfazendo:
$$\begin{cases} P > 0 \\ A^{\top}P + PA + 2\sigma P < 0 \\ A^{\top}P + PA + 2\beta P > 0 \end{cases}$$

#### $\mathbb{D}(q, r)$-estável (disco de centro $(-q, 0)$ e raio $r$)
A matriz $A \in \mathbb{R}^{n \times n}$ é $\mathbb{D}(q, r)$-estável se e somente se existir uma matriz $P \in \mathbb{S}^{n}$ tal que:
$$\begin{cases} P > 0 \\ (A + qI)^{\top}P(A + qI) - r^{2}P < 0 \end{cases}$$

---

### Interseção de Regiões ($\mathbb{D} = \mathbb{H}_{\sigma} \cap \mathbb{D}(q, r)$)

#### Definição
No caso de $\mathbb{D} = \mathbb{H}_{\sigma} \cap \mathbb{D}(q, r)$, ambas as condições devem ser satisfeitas. Portanto, a matriz $A$ é $\mathcal{D}$-estável se e somente se existir uma matriz $P \in \mathbb{S}^{n}$ tal que:
$$(A + \sigma I)^{\top}P + P(A + \sigma I) < 0$$
$$\begin{bmatrix} -rP & qP + AP \\ qP + PA^{\top} & -rP \end{bmatrix} < 0$$

#### Exemplo 2
Verifique a $\mathcal{D}$-estabilidade do seguinte sistema linear:
$$\dot{x}(t) = \begin{bmatrix} -4.2386 & -0.2026 & 0.7193 \\ 2.6649 & -2.8342 & 0.0175 \\ 0.0344 & 0.0005 & -3.1772 \end{bmatrix} x(t)$$
sendo $\mathbb{D} = \mathbb{H}_{\alpha} \cap \mathbb{D}(q, r)$ com $\alpha = 2$, $q = 3$ e $r = 3$.

---

## 2. Regiões LMIs

### Definição (Região LMI e Função Característica)
Seja $\mathbb{D}$ uma região no plano complexo. Se existirem matrizes $L \in \mathbb{S}^{m}$ e $M \in \mathbb{R}^{m \times m}$ tais que:
$$\mathbb{D} = \left\{ s \mid s \in \mathbb{C}, \; L + sM + \overline{s}M^{\top} < 0 \right\}$$
então $\mathbb{D}$ é chamada de **região LMI** e é geralmente denotada por $\mathbb{D}_{(L, M)}$. A função:
$$F_{\mathbb{D}}(s) = L + sM + \overline{s}M^{\top}$$
é chamada de **função característica** da região LMI $\mathbb{D}_{(L, M)}$.

### Propriedade (Convexidade e Simetria)
Uma região LMI é convexa e simétrica em relação ao eixo real.

* **Prova:** Fazendo $s^{*} = \theta s_{1} + (1 - \theta)s_{2}$, com $0 \le \theta \le 1$, tem-se:
  $$L + s^{*}M + \overline{s^{*}}M^{\top} = L + (\theta s_{1} + (1 - \theta)s_{2})M + (\theta\overline{s}_{1} + (1 - \theta)\overline{s}_{2})M^{\top}$$
  $$= L + \theta s_{1}M + \theta\overline{s}_{1}M^{\top} + (1 - \theta)s_{2}M + (1 - \theta)\overline{s}_{2}M^{\top}$$
  $$= \theta(L + s_{1}M + \overline{s}_{1}M^{\top}) + (1 - \theta)(L + s_{2}M + \overline{s}_{2}M^{\top}) < 0$$

### Exemplo (Semiplano $\mathbb{H}_{\alpha}$)
O semiplano $\mathbb{H}_{\alpha} = \{x + jy \mid x < -\alpha < 0\}$ é uma região LMI porque:
$$\mathbb{H}_{\alpha} = \{x + jy \mid x < -\alpha\} = \{s \mid \text{Re}(s) < -\alpha\} = \left\{s \;\middle|\; \frac{1}{2}(s + \overline{s}) < -\alpha\right\} = \{s \mid 2\alpha + s + \overline{s} < 0\}$$
Isto é, $\mathbb{H}_{\alpha}$ é uma região LMI com $L = 2\alpha$ e $M = 1$. Portanto, a função característica é:
$$F_{\mathbb{H}_{\alpha}}(s) = 2\alpha + s + \overline{s}$$

### Caracterização Geral via Produto de Kronecker

#### Teorema 1
Seja $\mathbb{D} = \mathbb{D}_{(L, M)}$ uma região LMI, cuja função característica é $F_{\mathbb{D}}(s) = L + sM + \overline{s}M^{\top}$. Então, uma matriz $A \in \mathbb{R}^{n \times n}$ é $\mathbb{D}_{(L, M)}$-estável se e somente se existir uma matriz simétrica definida positiva $P$ tal que:
$$R_{\mathbb{D}}(A, P) = L \otimes P + M \otimes (AP) + M^{\top} \otimes (AP)^{\top} < 0$$
em que $\otimes$ representa o **produto de Kronecker**.

> **Lembrando:** O produto de Kronecker de um par de matrizes $A \in \mathbb{R}^{m \times n}$ e $B \in \mathbb{R}^{p \times q}$ é definido como:
> $$A \otimes B = \begin{bmatrix} a_{11}B & a_{12}B & \cdots & a_{1n}B \\ a_{21}B & a_{22}B & \cdots & a_{2n}B \\ \vdots & \vdots & \ddots & \vdots \\ a_{m1}B & a_{m2}B & \cdots & a_{mn}B \end{bmatrix} \in \mathbb{R}^{mp \times nq}$$[cite: 137, 138, 139, 140, 141, 142, 143, 144]