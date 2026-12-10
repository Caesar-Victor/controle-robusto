# Normas H∞ e H2

**Prof. Luciano Frezzato**

Escola Politécnica  
Universidade de São Paulo

---

# Norma H∞

## 1. Norma H∞: definição

Considere um sistema linear invariante no tempo:

\[
\delta[x]=Ax+Bw
\]

\[
y=Cx+Dw
\]

em que:

- \(x\in\mathbb{R}^{n_x}\) representa o vetor de estados;
- \(w\in\mathbb{R}^{n_w}\) é uma entrada exógena;
- \(y\in\mathbb{R}^{n_y}\) é a saída medida;
- \(\delta[x]\) representa o operador derivada temporal, \(\delta[x]=\frac{d}{dt}x\), para sistemas contínuos, ou o operador avanço, \(\delta[x]=x_{k+1}\), para sistemas discretos.

A matriz de transferência da entrada \(w\) para a saída \(y\) é:

\[
H(\zeta)=C(\zeta I-A)^{-1}B+D
\]

sendo \(\zeta=s\), no caso contínuo, ou \(\zeta=z\), no caso discreto.

## 2. Norma H∞: definição MIMO e SISO

### Norma H∞ (MIMO)

\[
\|H(s)\|_\infty=
\sup_{\omega\in\mathbb{R}}\sigma_{\max}(H(j\omega))
\]

ou

\[
\|H(z)\|_\infty=
\sup_{\omega\in[-\pi,\pi]}
\sigma_{\max}(H(e^{j\omega}))
\]

Os valores singulares \(\sigma_i\), para \(i=1,\ldots,\min(n_w,n_y)\), são dados por:

\[
\sigma_i=
\left(\lambda_i(H(\cdot)^*H(\cdot))\right)^{1/2}
\]

### Norma H∞ (SISO)

\[
\|H(s)\|_\infty=
\sup_{\omega\in\mathbb{R}}|H(j\omega)|
\]

ou

\[
\|H(z)\|_\infty=
\sup_{\omega\in[-\pi,\pi]}|H(e^{j\omega})|
\]

## 3. Exemplos de sistemas SISO e MIMO

São apresentados exemplos gráficos para sistemas contínuos e discretos:

- **Sistemas SISO:** gráficos da magnitude da resposta em frequência.
- **Sistemas MIMO:** gráficos dos valores singulares em função da frequência.

---

## 4. Norma H∞: ganho induzido L2 (ℓ2)

Considerando que \(w\) é um sinal de energia, isto é,

\[
\int_0^\infty w(t)^\top w(t)\,dt<+\infty
\iff w(t)\in L_2
\qquad \text{(caso contínuo)}
\]

e

\[
\sum_{k=0}^\infty w(k)^\top w(k)<+\infty
\iff w(k)\in\ell_2
\qquad \text{(caso discreto)}
\]

então a norma H∞ pode ser caracterizada pelo menor valor \(\gamma\) tal que:

\[
\|y(t)\|_2\leq\gamma\|w(t)\|_2,
\qquad w(t)\in L_2
\]

\[
\|y(k)\|_2\leq\gamma\|w(k)\|_2,
\qquad w(k)\in\ell_2
\]

De forma equivalente, estabelece-se que:

\[
\|H(\zeta)\|_\infty<\gamma
\iff
y(\cdot)^\top y(\cdot)
\leq
\gamma^2w(\cdot)^\top w(\cdot)
\]

## 5. Bounded Real Lemma: caso contínuo

A norma H∞ de um sistema estável com condições iniciais nulas pode ser caracterizada por meio de uma função de Lyapunov:

\[
V(x)=x^\top Px,
\qquad P=P^\top\succ0
\]

impondo:

\[
\dot V+y^\top y-\gamma^2w^\top w\leq0
\]

Expandindo a relação acima e agrupando os termos, tem-se:

\[
\begin{bmatrix}
x\\
w
\end{bmatrix}^{\top}
\begin{bmatrix}
A^\top P+PA+C^\top C & \star\\
B^\top P+D^\top C & D^\top D-\gamma^2I
\end{bmatrix}
\begin{bmatrix}
x\\
w
\end{bmatrix}
\leq0
\]

### Bounded Real Lemma (caso contínuo)

Um sistema assintoticamente estável possui norma H∞ dada por:

\[
\|H(s)\|_\infty\leq\gamma
\]

se e somente se existir uma matriz simétrica definida positiva \(P\) tal que:

\[
\begin{bmatrix}
A^\top P+PA+C^\top C & \star\\
B^\top P+D^\top C & D^\top D-\gamma^2I
\end{bmatrix}
\prec0
\]

## 6. Bounded Real Lemma: formas alternativas

Formas alternativas do BRL podem ser obtidas por meio de manipulações.

Por exemplo, pelo complemento de Schur:

\[
\begin{bmatrix}
A^\top P+PA+C^\top C & \star\\
B^\top P+D^\top C & D^\top D-\gamma^2I
\end{bmatrix}
\prec0
\]

é equivalente a:

\[
\begin{bmatrix}
A^\top P+PA & \star & \star\\
B^\top P & -\gamma^2I & \star\\
C & D & -I
\end{bmatrix}
\prec0
\]

Uma transformação adicional, utilizando congruência, resulta em:

\[
\begin{bmatrix}
A^\top(\gamma^{-2}P)+(\gamma^{-2}P)A & \star & \star\\
B^\top(\gamma^{-2}P) & -I & \star\\
C & D & -\gamma^2I
\end{bmatrix}
\prec0
\]

## 7. Bounded Real Lemma: caso discreto

A norma H∞ de um sistema estável com condições iniciais nulas pode ser caracterizada por meio de uma função de Lyapunov:

\[
V(x_k)=x_k^\top Px_k,
\qquad P=P^\top\succ0
\]

impondo:

\[
\Delta V(x_k)+y_k^\top y_k-\gamma^2w_k^\top w_k<0
\]

Expandindo a relação acima e agrupando os termos:

\[
\begin{bmatrix}
x_k\\
w_k
\end{bmatrix}^{\top}
\begin{bmatrix}
A^\top PA-P+C^\top C & \star\\
B^\top PA+D^\top C & B^\top PB+D^\top D-\gamma^2I
\end{bmatrix}
\begin{bmatrix}
x_k\\
w_k
\end{bmatrix}
<0
\]

### Bounded Real Lemma (caso discreto)

Um sistema assintoticamente estável possui norma H∞ dada por:

\[
\|H(s)\|_\infty<\gamma
\]

se e somente se existir uma matriz simétrica definida positiva \(P\) tal que:

\[
\begin{bmatrix}
A^\top PA-P+C^\top C & \star\\
B^\top PA+D^\top C & B^\top PB+D^\top D-\gamma^2I
\end{bmatrix}
\prec0
\]

Uma forma equivalente é:

\[
\begin{bmatrix}
-P & \star & \star & \star\\
PA & -P & \star & \star\\
0 & B^\top P & -I & \star\\
C & 0 & D & -\gamma^2I
\end{bmatrix}
\prec0
\]

## 8. Determinação da norma H∞ por LMIs (caso contínuo)

A norma H∞ de um sistema contínuo pode ser determinada por meio de um procedimento convexo de otimização.

Para tanto, defina:

\[
\mu=\gamma^2
\]

e resolva:

\[
\begin{aligned}
\min\quad &\mu\\
\text{s.a.}\quad &P\succ0\\
&
\begin{bmatrix}
A^\top P+PA & \star & \star\\
B^\top P & -I & \star\\
C & D & -\mu I
\end{bmatrix}
\prec0
\end{aligned}
\]

Além disso, como:

\[
\|H(s)\|_\infty=\|H(s)^\top\|_\infty
\]

o seguinte problema de otimização dual também pode ser utilizado para determinar a norma H∞:

\[
\begin{aligned}
\min\quad &\mu\\
\text{s.a.}\quad &W\succ0\\
&
\begin{bmatrix}
WA^\top+AW & \star & \star\\
CW & -I & \star\\
B^\top & D^\top & -\mu I
\end{bmatrix}
\prec0
\end{aligned}
\]

## 9. Determinação da norma H∞ por LMIs (caso discreto)

Procedimentos convexos de otimização para determinação da norma H∞ para sistemas discretos podem ser obtidos de forma análoga ao realizado para sistemas contínuos.

Assim, definindo:

\[
\gamma^2=\mu
\]

tem-se:

\[
\begin{aligned}
\min\quad &\mu\\
\text{s.a.}\quad&
\begin{bmatrix}
-P & \star & \star & \star\\
PA & -P & \star & \star\\
0 & B^\top P & -I & \star\\
C & 0 & D & -\mu I
\end{bmatrix}
\prec0
\end{aligned}
\]

ou, por meio do problema dual:

\[
\begin{aligned}
\min\quad &\mu\\
\text{s.a.}\quad&
\begin{bmatrix}
-W & \star & \star & \star\\
WA^\top & -W & \star & \star\\
0 & CW & -I & \star\\
B^\top & 0 & D^\top & -\mu I
\end{bmatrix}
\prec0
\end{aligned}
\]

Note que a imposição adicional de \(P\succ0\) ou \(W\succ0\) não é necessária.

*(Por que?)*

## 10. Condições estendidas

Variáveis de folga podem ser utilizadas para obtenção de condições estendidas para o cômputo da norma H∞.

Note que a desigualdade:

\[
\dot V+y^\top y-\mu w^\top w<0
\]

pode ser escrita como:

\[
\xi_c^\top Q_c\xi_c<0
\]

com:

\[
Q_c=
\begin{bmatrix}
0&P&0&0\\
P&0&0&0\\
0&0&I&0\\
0&0&0&-\mu I
\end{bmatrix}
\]

e

\[
\xi_c=
\begin{bmatrix}
x\\
\dot x\\
y\\
w
\end{bmatrix}
\]

Então, da equivalência de 1 para 4 do lema de Finsler, existe \(P=P^\top\succ0\) tal que:

\[
\xi_c^\top Q_c\xi_c<0
\qquad
\forall\xi_c:B\xi_c=0
\]

se e somente se existirem \(P=P^\top\succ0\) e \(X\) tais que:

\[
Q_c+XB+B^\top X^\top\prec0
\tag{1}
\]

sendo:

\[
B=
\begin{bmatrix}
A&-I&0&B\\
C&0&-I&D
\end{bmatrix}
\]

## 11. Condições estendidas: caso discreto

Por sua vez, no caso de sistemas discretos, a desigualdade:

\[
\Delta V(x_k)+y_k^\top y_k-\mu w_k^\top w_k<0
\]

pode ser reescrita como:

\[
\xi_d^\top Q_d\xi_d<0
\]

com:

\[
Q_d=
\begin{bmatrix}
-P&0&0&0\\
0&P&0&0\\
0&0&I&0\\
0&0&0&-\mu I
\end{bmatrix}
\]

e

\[
\xi_d=
\begin{bmatrix}
x_k\\
x_{k+1}\\
y_k\\
w_k
\end{bmatrix}
\]

Assim, utilizando novamente a equivalência de 1 para 4 do lema de Finsler, tem-se que existe \(P=P^\top\succ0\) tal que:

\[
\xi_d^\top Q_d\xi_d<0
\qquad
\forall\xi_d:B\xi_d=0
\]

se e somente se existirem \(P=P^\top\succ0\) e \(X\) tais que:

\[
Q_d+XB+B^\top X^\top\prec0
\tag{2}
\]

sendo:

\[
B=
\begin{bmatrix}
A&-I&0&B\\
C&0&-I&D
\end{bmatrix}
\]

## 12. Condições estendidas: escolha das variáveis de folga

Note que a única diferença entre as desigualdades (1) e (2) são as matrizes \(Q_c\) e \(Q_d\).

Portanto, a partir de escolhas apropriadas para submatrizes de \(X\), a parcela:

\[
XB+B^\top X^\top
\]

pode ser utilizada tanto para compor uma condição de cômputo de norma H∞ para sistemas contínuos ou para sistemas discretos.

Escolhendo, por exemplo:

\[
X=
\begin{bmatrix}
F_1&G_1\\
F_2&G_2\\
F_3&G_3\\
F_4&G_4
\end{bmatrix}
\]

com:

\[
F_1,F_2\in\mathbb{R}^{n_x\times n_x}
\]

\[
F_3\in\mathbb{R}^{n_y\times n_x},
\qquad
F_4\in\mathbb{R}^{n_w\times n_x}
\]

\[
G_1,G_2\in\mathbb{R}^{n_x\times n_y}
\]

\[
G_3\in\mathbb{R}^{n_y\times n_y},
\qquad
G_4\in\mathbb{R}^{n_w\times n_y}
\]

obtêm-se as condições indicadas no próximo slide.

## 13. Condições estendidas: caso contínuo e discreto

### Caso contínuo

\[
\min\quad\mu
\]

sujeito a:

\[
P\succ0
\]

e

\[
\begin{bmatrix}
F_1A+A^\top F_1^\top+G_1C+C^\top G_1^\top
&\star&\star&\star\\
PA+F_2A+G_2C-F_1^\top
&-F_2-F_2^\top&\star&\star\\
F_3A+G_3C-G_1
&-F_3-G_2^\top&I-G_3-G_3^\top&\star\\
F_4A+G_4C+B^\top F_1^\top+D^\top G_1^\top
&B^\top F_2^\top+D^\top G_2^\top-F_4
&B^\top F_3^\top+D^\top G_3^\top-G_4
&F_4B+B^\top F_4^\top+G_4D+D^\top G_4^\top-\mu I
\end{bmatrix}
\prec0
\]

### Caso discreto

\[
\min\quad\mu
\]

sujeito a:

\[
P\succ0
\]

e

\[
\begin{bmatrix}
F_1A+A^\top F_1^\top+G_1C+C^\top G_1^\top-P
&\star&\star&\star\\
F_2A+G_2C-F_1^\top
&P-F_2-F_2^\top&\star&\star\\
F_3A+G_3C-G_1^\top
&-F_3-G_2^\top&I-G_3-G_3^\top&\star\\
F_4A+G_4C+B^\top F_1^\top+D^\top G_1^\top
&B^\top F_2^\top+D^\top G_2^\top-F_4
&B^\top F_3^\top+D^\top G_3^\top-G_4
&F_4B+B^\top F_4^\top+G_4D+D^\top G_4^\top-\mu I
\end{bmatrix}
\prec0
\]

---

# Norma H2

## 14. Norma H2: definição

Considere um sistema linear invariante no tempo:

\[
\delta[x]=Ax+Bw
\]

\[
y=Cx
\]

em que:

- \(x\in\mathbb{R}^{n_x}\) representa o vetor de estados;
- \(w\in\mathbb{R}^{n_w}\) é uma entrada exógena;
- \(y\in\mathbb{R}^{n_y}\) é a saída medida;
- \(\delta[x]\) representa o operador derivada temporal, \(\delta[x]=\frac{d}{dt}x\), para sistemas contínuos, ou o operador avanço, \(\delta[x]=x_{k+1}\), para sistemas discretos.

A matriz de transferência da entrada \(w\) para a saída \(y\) é:

\[
H(\zeta)=C(\zeta I-A)^{-1}B
\]

sendo:

\[
H(\zeta)=
\begin{bmatrix}
H_{11}(\zeta)&\cdots&H_{1n_w}(\zeta)\\
\vdots&\ddots&\vdots\\
H_{n_y1}(\zeta)&\cdots&H_{n_yn_w}(\zeta)
\end{bmatrix}
\]

e \(\zeta=s\), no caso contínuo, ou \(\zeta=z\), no caso discreto.

Para que a norma H2 seja finita, é necessário que os autovalores da matriz \(A\) possuam parte real negativa (caso contínuo) ou estejam contidos no círculo de raio unitário (caso discreto).

Note também que não existe o termo de transmissão direta de \(w\) para \(y\). Isso garante que a norma H2 para sistemas contínuos seja finita. No caso de sistemas discretos, essa ressalva não é necessária, sendo o valor da norma H2 acrescido de:

\[
\operatorname{Tr}(D^\top D)=\operatorname{Tr}(DD^\top)
\]

## 15. Norma H2: definição em termos frequenciais

Em termos frequenciais, a norma H2 é definida como:

### Caso contínuo

\[
\|H(s)\|_2^2
=
\frac{1}{2\pi}
\int_{-\infty}^{+\infty}
\sum_{i=1}^{n_y}
\sum_{k=1}^{n_w}
H_{ik}(\omega)^*H_{ik}(\omega)\,d\omega
\]

\[
=
\frac{1}{2\pi}
\int_{-\infty}^{+\infty}
\operatorname{Tr}(H(\omega)^*H(\omega))\,d\omega
\]

\[
=
\frac{1}{2\pi}
\int_{-\infty}^{+\infty}
\sum_i\sigma_i(H(\omega))^2\,d\omega
\]

### Caso discreto

\[
\|H(z)\|_2^2
=
\frac{1}{2\pi}
\int_{-\pi}^{+\pi}
\sum_{i=1}^{n_y}
\sum_{k=1}^{n_w}
H_{ik}(e^{j\omega})^*H_{ik}(e^{j\omega})\,d\omega
\]

\[
=
\frac{1}{2\pi}
\int_{-\pi}^{+\pi}
\operatorname{Tr}(H(e^{j\omega})^*H(e^{j\omega}))\,d\omega
\]

\[
=
\frac{1}{2\pi}
\int_{-\pi}^{+\pi}
\sum_i\sigma_i(H(e^{j\omega}))^2\,d\omega
\]

## 16. Norma H2: exemplos gráficos

São apresentados exemplos gráficos da norma H2 para sistemas contínuos e discretos.

### Caso contínuo

\[
H(s)=
\frac{s^3+8s^2+21s+18}
{s^4+4s^3+23s^2+38s+34}
\]

A área sob o gráfico de \(|H(j\omega)|^2\) permite obter:

\[
\|H(s)\|_2=0{,}9463
\]

### Caso discreto

\[
H(z)=
\frac{0{,}6z^2+0{,}9z+1}
{z^4+1{,}3z^3+0{,}21z^2-0{,}48z-0{,}19}
\]

A área sob o gráfico de \(|H(e^{j\omega})|^2\) permite obter:

\[
\|H(z)\|_2=1{,}7152
\]

## 17. Norma H2: definição em termos temporais

Em termos temporais, a norma H2 pode ser obtida da resposta ao impulso do sistema (Teorema de Parseval).

### Caso contínuo

\[
\|H(s)\|_2^2
=
\int_{-\infty}^{+\infty}
\sum_{i=1}^{n_y}\sum_{k=1}^{n_w}
h_{ik}(t)^*h_{ik}(t)\,dt
\]

\[
=
\int_{-\infty}^{+\infty}
\operatorname{Tr}(h(t)^*h(t))\,dt
\]

\[
=
\int_{-\infty}^{+\infty}
\operatorname{Tr}(h(t)h(t)^*)\,dt
\]

### Caso discreto

\[
\|H(z)\|_2^2
=
\sum_{k=0}^{+\infty}
\operatorname{Tr}(h(k)^*h(k))
\]

\[
=
\sum_{k=0}^{+\infty}
\operatorname{Tr}(h(k)h(k)^*)
\]

## 18. Norma H2: espaço de estados (caso contínuo)

A partir da representação em espaço de estados do sistema, a resposta ao impulso é dada por:

\[
\mathcal{L}^{-1}\{H(s)\}=h(t)=
\begin{cases}
Ce^{At}B,&t\geq0\\
0,&t<0
\end{cases}
\]

Logo, a norma H2 é calculada como:

\[
\|H(s)\|_2^2
=
\int_{-\infty}^{+\infty}
\operatorname{Tr}(h(t)^*h(t))\,dt
\]

\[
=
\int_{-\infty}^{+\infty}
\operatorname{Tr}(h(t)h(t)^*)\,dt
\]

\[
=
\int_0^{+\infty}
\operatorname{Tr}(B^*e^{A^*t}C^*Ce^{At}B)\,dt
\]

\[
=
\int_0^{+\infty}
\operatorname{Tr}(Ce^{At}BB^*e^{A^*t}C^*)\,dt
\]

Os gramianos de controlabilidade \((A,B)\) e de observabilidade \((A,C)\) são, respectivamente, dados por:

\[
W_c=
\int_0^\infty e^{At}BB^*e^{A^*t}\,dt
\]

\[
W_o=
\int_0^\infty e^{A^*t}C^*Ce^{At}\,dt
\]

e satisfazem as equações de Lyapunov:

\[
AW_c+W_cA^*+BB^*=0
\]

\[
A^*W_o+W_oA+C^*C=0
\]

Portanto:

\[
\boxed{
\|H(s)\|_2^2
=
\operatorname{Tr}(B^*W_oB)
=
\operatorname{Tr}(CW_cC^*)
}
\]

## 19. Norma H2: espaço de estados (caso discreto)

De forma análoga, para o caso discreto tem-se que a resposta ao impulso é:

\[
\mathcal{Z}^{-1}\{H(z)\}=h(k)=
\begin{cases}
CA^kB,&k\geq0\\
0,&k<0
\end{cases}
\]

Logo, a norma H2 é calculada como:

\[
\|H(z)\|_2^2
=
\sum_{k=0}^{+\infty}\operatorname{Tr}(h(k)^*h(k))
\]

\[
=
\sum_{k=0}^{+\infty}\operatorname{Tr}(h(k)h(k)^*)
\]

\[
=
\sum_{k=0}^{+\infty}
\operatorname{Tr}(B^*(A^*)^kC^*CA^kB)
\]

\[
=
\sum_{k=0}^{+\infty}
\operatorname{Tr}(CA^kBB^*(A^*)^kC^*)
\]

Os gramianos de controlabilidade \((A,B)\) e de observabilidade \((A,C)\) são, respectivamente, dados por:

\[
W_c=
\sum_{k=0}^{\infty}A^kBB^*(A^*)^k
\]

\[
W_o=
\sum_{k=0}^{\infty}(A^*)^kC^*CA^k
\]

e satisfazem as equações:

\[
AW_cA^*-W_c+BB^*=0
\]

\[
A^*W_oA-W_o+C^*C=0
\]

Portanto:

\[
\boxed{
\|H(z)\|_2^2
=
\operatorname{Tr}(B^*W_oB)
=
\operatorname{Tr}(CW_cC^*)
}
\]

## 20. Determinação da norma H2 por LMIs (caso contínuo)

A norma H2 de um sistema contínuo pode ser determinada por meio de um procedimento convexo de otimização.

\[
\begin{aligned}
\min\quad &\operatorname{Tr}(B^\top PB)
=\operatorname{Tr}(BB^\top P)\\
\text{s.a.}\quad &P\succ0\\
&A^\top P+PA+C^\top C\prec0
\end{aligned}
\]

Ou, de forma equivalente:

\[
\begin{aligned}
\min\quad &\operatorname{Tr}(CWC^\top)
=\operatorname{Tr}(C^\top CW)\\
\text{s.a.}\quad &W\succ0\\
&WA^\top+AW+BB^\top\prec0
\end{aligned}
\]

Na solução ótima:

\[
\|H(s)\|_2^2
=
\operatorname{Tr}(B^\top PB)
=
\operatorname{Tr}(CWC^\top)
\]

## 21. Determinação da norma H2 por LMIs (caso contínuo): variável de folga

Alternativamente, pode-se utilizar um escalar e uma matriz de folga, com dimensões compatíveis, para determinação da norma H2.

\[
\begin{aligned}
\min\quad &\mu_2\\
\text{s.a.}\quad &\mu_2\geq\operatorname{Tr}(X)\\
&
\begin{bmatrix}
X&B^\top P\\
PB&P
\end{bmatrix}
\succ0\\
&
\begin{bmatrix}
A^\top P+PA&C^\top\\
C&-I
\end{bmatrix}
\prec0
\end{aligned}
\tag{3}
\]

Ou, usando o gramiano de controlabilidade:

\[
\begin{aligned}
\min\quad &\mu_2\\
\text{s.a.}\quad &\mu_2\geq\operatorname{Tr}(X)\\
&
\begin{bmatrix}
X&CW\\
WC^\top&W
\end{bmatrix}
\succ0\\
&
\begin{bmatrix}
WA^\top+AW&B\\
B^\top&-I
\end{bmatrix}
\prec0
\end{aligned}
\]

Na solução ótima:

\[
\|H(s)\|_2=\mu
\]

## 22. Determinação da norma H2 por LMIs (caso discreto)

Um procedimento convexo de otimização também pode ser utilizado para determinar a norma H2 de sistemas discretos.

\[
\begin{aligned}
\min\quad &\operatorname{Tr}(B^\top PB)
=\operatorname{Tr}(BB^\top P)\\
\text{s.a.}\quad &P\succ0\\
&A^\top PA-P+C^\top C\prec0
\end{aligned}
\]

Ou, de forma equivalente:

\[
\begin{aligned}
\min\quad &\operatorname{Tr}(CWC^\top)
=\operatorname{Tr}(C^\top CW)\\
\text{s.a.}\quad &W\succ0\\
&AWA^\top-W+BB^\top\prec0
\end{aligned}
\]

Na solução ótima:

\[
\|H(z)\|_2^2
=
\operatorname{Tr}(B^\top PB)
=
\operatorname{Tr}(CWC^\top)
\]

## 23. Determinação da norma H2 por LMIs (caso discreto): variável de folga

A determinação da norma H2 também pode ser feita introduzindo um escalar e uma matriz de folga, assim como no caso contínuo.

\[
\begin{aligned}
\min\quad &\mu_2\\
\text{s.a.}\quad &\mu_2\geq\operatorname{Tr}(X)\\
&
\begin{bmatrix}
X&B^\top P\\
PB&P
\end{bmatrix}
\succ0\\
&
\begin{bmatrix}
-P& A^\top P&C^\top\\
PA&-P&0\\
C&0&-I
\end{bmatrix}
\prec0
\end{aligned}
\tag{4}
\]

Ou, de maneira equivalente:

\[
\begin{aligned}
\min\quad &\mu_2\\
\text{s.a.}\quad &\mu_2\geq\operatorname{Tr}(X)\\
&
\begin{bmatrix}
X&CW\\
WC^\top&W
\end{bmatrix}
\succ0\\
&
\begin{bmatrix}
-W&AW&B\\
WA^\top&-W&0\\
B^\top&0&-I
\end{bmatrix}
\prec0
\end{aligned}
\]

Na solução ótima:

\[
\|H(z)\|_2=\mu
\]

## 24. Condições estendidas

Variáveis de folga adicionais podem ser utilizadas para obter condições mais relaxadas para o cômputo da norma H2.

Tomando as condições referentes ao gramiano de observabilidade, casos contínuo (3) e discreto (4), pode-se reescrevê-las como:

\[
B_t^{\perp\top}Q_tB_t^\perp\succ0
\qquad
\text{(condição de traço)}
\]

\[
B_{gc}^{\perp\top}Q_{gc}B_{gc}^\perp\prec0
\qquad
\text{(gramiano sistemas contínuos)}
\]

\[
B_{gd}^{\perp\top}Q_{gd}B_{gd}^\perp\prec0
\qquad
\text{(gramiano sistemas discretos)}
\]

sendo:

\[
B_t=
\begin{bmatrix}
I\\
B
\end{bmatrix}
\]

\[
B_{gc}=B_{gd}=
\begin{bmatrix}
I\\
A\\
C
\end{bmatrix}
\]

\[
Q_t=
\begin{bmatrix}
X&0\\
0&-P
\end{bmatrix}
\]

\[
Q_{gc}=
\begin{bmatrix}
0&P&0\\
P&0&0\\
0&0&I
\end{bmatrix}
\]

\[
Q_{gd}=
\begin{bmatrix}
-P&0&0\\
0&P&0\\
0&0&I
\end{bmatrix}
\]

Utilizando a equivalência 2–4 do Lema de Finsler e a partir de partições apropriadas para as matrizes de folga \(X\), obtêm-se as seguintes condições estendidas.

## 25. Condições estendidas (gramiano de observabilidade)

### Sistemas contínuos

\[
\begin{aligned}
\min\quad &\mu_2\\
\text{s.a.}\quad &\mu_2\geq\operatorname{Tr}(X)\\
&P\succ0\\
&
\begin{bmatrix}
X+JB+B^\top J^\top&\star\\
HB-J&-P-H-H^\top
\end{bmatrix}
\succ0\\
&
\begin{bmatrix}
A^\top F_1+F_1^\top A+G_1C+C^\top G_1^\top
&\star&\star\\
P+F_2A+G_2C-F_1^\top
&-F_2-F_2^\top&\star\\
F_3A+G_3C-G_1^\top
&-F_3-G_2^\top&I-G_3-G_3^\top
\end{bmatrix}
\prec0
\end{aligned}
\]

### Sistemas discretos

\[
\begin{aligned}
\min\quad &\mu_2\\
\text{s.a.}\quad &\mu_2\geq\operatorname{Tr}(X)\\
&P\succ0\\
&
\begin{bmatrix}
X+JB+B^\top J^\top&\star\\
HB-J&-P-H-H^\top
\end{bmatrix}
\succ0\\
&
\begin{bmatrix}
A^\top F_1+F_1^\top A+G_1C+C^\top G_1^\top-P
&\star&\star\\
F_2A+G_2C-F_1^\top
&P-F_2-F_2^\top&\star\\
F_3A+G_3C-G_1^\top
&-F_3-G_2^\top&I-G_3-G_3^\top
\end{bmatrix}
\prec0
\end{aligned}
\]

## 26. Condições estendidas (gramiano de controlabilidade)

### Sistemas contínuos

\[
\begin{aligned}
\min\quad &\mu_2\\
\text{s.a.}\quad &\mu_2\geq\operatorname{Tr}(X)\\
&W\succ0\\
&
\begin{bmatrix}
X+JC^\top+CJ^\top&\star\\
HC-J&-W-H-H^\top
\end{bmatrix}
\succ0\\
&
\begin{bmatrix}
AF_1^\top+F_1A^\top+G_1B^\top+BG_1^\top
&\star&\star\\
W+F_2A^\top+G_2B^\top-F_1^\top
&-F_2-F_2^\top&\star\\
F_3A^\top+G_3B^\top-G_1^\top
&-F_3-G_2^\top&I-G_3-G_3^\top
\end{bmatrix}
\prec0
\end{aligned}
\]

### Sistemas discretos

\[
\begin{aligned}
\min\quad &\mu_2\\
\text{s.a.}\quad &\mu_2\geq\operatorname{Tr}(X)\\
&W\succ0\\
&
\begin{bmatrix}
X+JC^\top+CJ^\top&\star\\
HC-J&-W-H-H^\top
\end{bmatrix}
\succ0\\
&
\begin{bmatrix}
AF_1^\top+F_1A^\top+G_1B^\top+BG_1^\top
&\star&\star\\
F_2A^\top+G_2B^\top-F_1^\top
&W-F_2-F_2^\top&\star\\
F_3A^\top+G_3B^\top-G_1^\top
&-F_3-G_2^\top&I-G_3-G_3^\top
\end{bmatrix}
\prec0
\end{aligned}