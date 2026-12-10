**Palavras-chave:** robô móvel; rastreamento de trajetória; LPV;
controle robusto; $H_\infty$; MATLAB/Simulink.

# Introdução

O objetivo do projeto é reproduzir a estratégia apresentada no artigo
*Robust $H_\infty$ Controller Based on Variable Gain Linear Parameter
Varying and Pole Assignment of Nonholonomic Mobile Robot Trajectory
Tracking* e, posteriormente, utilizá-la como base para experimentos
complementares.

A metodologia combina uma representação Linear a Parâmetros Variantes
(LPV), que permite adaptar o modelo e os ganhos do controlador a um
parâmetro variável do movimento, com uma síntese $H_\infty$ e restrições
de posicionamento de polos. O desenvolvimento foi dividido em duas
implementações: `hinfcar`, destinada à reprodução do artigo, e `simul`,
reservada aos estudos adicionais.

# Modelagem do robô móvel

## Modelo cinemático

Considera-se um robô diferencial com duas rodas de tração. Seja
$(x_F,y_F)$ a posição do ponto de referência do robô e $\theta$ sua
orientação. A relação entre as velocidades lineares das rodas, $v_l$ e
$v_r$, e o movimento do robô é

$$\begin{equation}
\begin{bmatrix}\dot{x}_F\\\dot{y}_F\\\dot{\theta}\end{bmatrix}
=
S(\theta)\begin{bmatrix}v_l\\v_r\end{bmatrix},
\label{eq:cinematica}
\end{equation}$$ em que $$\begin{equation}
S(\theta)=
\begin{bmatrix}
\frac{r}{2}\cos\theta+\frac{dr}{2L}\sin\theta &
\frac{r}{2}\cos\theta-\frac{dr}{2L}\sin\theta\\
\frac{r}{2}\sin\theta-\frac{dr}{2L}\cos\theta &
\frac{r}{2}\sin\theta+\frac{dr}{2L}\cos\theta\\
-\frac{r}{2L} & \frac{r}{2L}
\end{bmatrix}.
\end{equation}$$ Os parâmetros $r$, $L$ e $d$ representam os parâmetros
geométricos definidos no modelo do artigo. A restrição não holonômica,
que impede o movimento lateral instantâneo, é expressa por
$$\begin{equation}
A^T(q)\dot q=0,\qquad
A^T(q)=\begin{bmatrix}\sin\theta&-\cos\theta&d\end{bmatrix}.
\label{eq:restricao}
\end{equation}$$

## Modelo dinâmico

Considerando as restrições de movimento, a dinâmica do robô é descrita
por $$\begin{equation}
M(q)\ddot q+V(q,\dot q)\dot q=B(q)\tau+A^T(q)\lambda,
\label{eq:dinamica}
\end{equation}$$ em que $M(q)$ é a matriz de inércia, $V(q,\dot q)$
reúne os termos dependentes da velocidade, $\tau$ contém os torques
aplicados às rodas e $\lambda$ é o multiplicador associado à restrição.

Utilizando a transformação de velocidades $\dot q=S(q)\dot v$ e
projetando a dinâmica no espaço admissível de movimento, obtém-se
$$\begin{equation}
M_1\ddot v=\tau,\qquad M_1=S^TMS.
\label{eq:dinamica-reduzida}
\end{equation}$$ Para o projeto de rastreamento em coordenadas
cartesianas, utiliza-se $$\begin{equation}
M_2\ddot q_1+V_2\dot q_1=\tau,
\label{eq:dinamica-cartesiana}
\end{equation}$$ com $$\begin{equation}
M_2=M_1J^{-1},\quad
V_2=-M_1J^{-1}\dot J J^{-1},\quad
q_1=\begin{bmatrix}x_F\\y_F\end{bmatrix},
\end{equation}$$ onde $J$ relaciona as velocidades das rodas ao
movimento no plano.

# Obtenção do modelo LPV

Seja $q_{1d}$ a posição desejada e $q_1$ a posição efetiva do robô. O
erro de rastreamento é $$\begin{equation}
e=q_{1d}-q_1,\qquad \dot e=\dot q_{1d}-\dot q_1.
\label{eq:erro}
\end{equation}$$ A lei de controle combina uma parcela nominal,
associada à trajetória desejada, e uma entrada auxiliar $u$:
$$\begin{equation}
\tau=M_2\ddot q_{1d}+V_2\dot q_{1d}+u.
\label{eq:lei-controle}
\end{equation}$$ Definindo os estados $$\begin{equation}
x_1=e,\qquad x_2=\dot e+e,\qquad
x=\begin{bmatrix}x_1\\x_2\end{bmatrix},
\label{eq:estados}
\end{equation}$$ o sistema assume a forma $$\begin{equation}
\dot x=A(\theta)x+B(\theta)u,
\label{eq:modelo-lpv}
\end{equation}$$ com $$\begin{equation}
A(\theta)=
\begin{bmatrix}-I&I\\J^{-1}f-I&-J^{-1}f+I\end{bmatrix},
\qquad
B(\theta)=\begin{bmatrix}0\\J^{-1}\end{bmatrix}.
\label{eq:matrizes-lpv}
\end{equation}$$

A dependência em $\theta$ é representada pela combinação convexa de dois
modelos locais: $$\begin{equation}
A(\theta)=\sum_{i=1}^{2}\rho_i(\theta)A(\phi_{mi}),\quad
B(\theta)=\sum_{i=1}^{2}\rho_i(\theta)B(\phi_{mi}),
\end{equation}$$ em que $$\begin{equation}
\rho_1(\theta)=\frac{\theta_{\max}-\theta}{\theta_{\max}-\theta_{\min}},
\quad
\rho_2(\theta)=\frac{\theta-\theta_{\min}}{\theta_{\max}-\theta_{\min}},
\quad \rho_1+\rho_2=1.
\label{eq:pesos}
\end{equation}$$ Assim, $\theta$ determina a participação de cada modelo
local e a interpolação dos ganhos do controlador.

# Síntese do controlador robusto $H_\infty$

Considera-se a planta generalizada $$\begin{equation}
\begin{cases}
\dot x=Ax+B_1w+B_2u,\\
z=C_1x,
\end{cases}
\label{eq:planta-generalizada}
\end{equation}$$ em que $w$ representa a perturbação e $z$ a saída de
desempenho. Com realimentação de estados $u=Kx$, a função de
transferência entre perturbação e saída é $$\begin{equation}
T_{wz}(s)=C_1(sI-A-B_2K)^{-1}B_1.
\end{equation}$$ O critério $H_\infty$ impõe o limite $$\begin{equation}
\|T_{wz}\|_\infty<\gamma,\qquad \gamma>0.
\label{eq:criterio-hinf}
\end{equation}$$

A síntese é formulada por desigualdades matriciais lineares (LMIs),
introduzindo-se $X=X^T>0$ e $W=KX$. Uma condição associada ao desempenho
$H_\infty$ é $$\begin{equation}
\begin{bmatrix}
AX+B_2W+(AX+B_2W)^T & B_1 & X^TC_1^T\\
B_1^T & -\gamma I & 0\\
C_1X & 0 & -\gamma I
\end{bmatrix}<0.
\label{eq:lmi}
\end{equation}$$ O projeto também considera restrições de posicionamento
dos polos na região desejada. Após resolver o problema de otimização, os
ganhos locais são recuperados e interpolados por $$\begin{equation}
K(\theta)=\rho_1(\theta)K_1+\rho_2(\theta)K_2.
\label{eq:ganho}
\end{equation}$$ Essa sequência fornece os ganhos utilizados pelo
controlador durante o movimento.

# Implementação e resultados

A reprodução foi realizada na implementação `hinfcar`, mantendo os
parâmetros e valores de referência do artigo. Durante os testes, foram
identificadas inconsistências no cálculo do ângulo $\theta$ e na função
`transfun`, que afetavam o comportamento do controlador.

O cálculo de $\theta$ foi ajustado com uma verificação da componente de
velocidade no eixo $x$. Quando seu valor é próximo de zero, o ângulo é
definido conforme o sinal da componente no eixo $y$; nos demais casos,
utiliza-se a razão entre as componentes de velocidade. Também foram
realizados ajustes em `transfun`. Com essas correções, foram obtidos
resultados satisfatórios na geração e no rastreamento do círculo
unitário.

A depuração foi realizada com o modo *Step* do Simulink, acompanhando os
sinais ao longo dos caminhos entre os blocos. Isso permitiu observar
valores intermediários e identificar inconsistências na transmissão e no
processamento das variáveis.

## Estrutura da planta

A [1](#fig:planta){reference-type="ref+label" reference="fig:planta"}
apresenta o subsistema da planta, responsável por atualizar o
comportamento do robô a partir dos sinais de controle.

<figure id="fig:planta" data-latex-placement="H">
<img src="./bloco da planta.png" style="width:85.0%" />
<figcaption>Diagrama do bloco da planta do robô móvel no
Simulink.</figcaption>
</figure>

## Geração e rastreamento da trajetória

O bloco de geração fornece as posições desejadas utilizadas no cálculo
do erro de rastreamento. A trajetória circular unitária empregada nos
ensaios é apresentada nas figuras a seguir.

<figure id="fig:gerador" data-latex-placement="H">
<img src="./criador de trajetoria.png" style="width:85.0%" />
<figcaption>Bloco responsável pela geração da trajetória de
referência.</figcaption>
</figure>

<figure id="fig:referencia" data-latex-placement="H">
<img src="./trajetoria criada.png" style="width:75.0%" />
<figcaption>Trajetória circular unitária utilizada como
referência.</figcaption>
</figure>

Após os ajustes descritos, o robô apresentou rastreamento satisfatório
da trajetória de referência, conforme observado na
[4](#fig:rastreamento){reference-type="ref+label"
reference="fig:rastreamento"}.

<figure id="fig:rastreamento" data-latex-placement="H">
<img src="./trajetoria seguida.png" style="width:75.0%" />
<figcaption>Trajetória percorrida pelo robô durante a
simulação.</figcaption>
</figure>

# Próximas etapas

Com a reprodução do comportamento de referência na implementação
`hinfcar`, a próxima etapa consiste em desenvolver, na implementação
`simul`, uma estratégia que considere a penalização do esforço de
controle por meio da matriz de ponderação $R_u$.

Pretende-se avaliar se essa modificação permite obter ganhos de controle
de menor magnitude, especialmente $K_2$, sem comprometer o rastreamento.
A comparação considerará o erro em relação à trajetória desejada e a
intensidade dos sinais de controle aplicados.

# Uso de ferramentas de inteligência artificial

Ferramentas de inteligência artificial foram utilizadas como apoio à
identificação de falhas na implementação e ao aprendizado dos recursos
do MATLAB e do Simulink. Seu uso auxiliou a investigação de
inconsistências e a compreensão das ferramentas empregadas nas
simulações, bem como no auxilio a estruturação de textos em latex e
organização e auxilio a pesquisa.
