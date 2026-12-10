# Códigos MATLAB — Síntese de Controle por Realimentação de Estados (Caso Contínuo)

**Disciplina:** PTC5920 - Controle de Sistemas Dinâmicos via Otimização  
**Ferramentas:** YALMIP (`sdpvar`, `blkvar`, `optimize`) e SeDuMi  

---

## 1. Realimentação de Estados — Caso LTI (`sinteseControleContinuoEstados.m`)

Determina um ganho estabilizante $u(t) = Kx(t)$ para um sistema linear invariante no tempo contínuo $\dot{x}(t) = Ax(t) + Bu(t)$, aplicando transformação de congruência ($W = P^{-1}$) e mudança de variáveis ($Z = KW$):

$$WA^{\top} + AW + BZ + Z^{\top}B^{\top} \le 0, \quad W = W^{\top} \ge 0$$

O ganho do controlador e a matriz de Lyapunov são recuperados por $K = ZW^{-1}$ e $P = W^{-1}$.

```matlab
function out = sinteseControleContinuoEstados(A,B)

nx = size(A,1);
nu = size(B,2);

W = sdpvar(nx,nx,'symmetric');
Z = sdpvar(nu,nx,'full');

LMIs = W >= 0;
LMIs = [LMIs, W*A' + A*W + B*Z + Z'*B' <= 0];

sol = optimize(LMIs,[],sdpsettings('solver','sedumi','verbose',1));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;
out.P = inv(double(W));
out.K = double(Z)/double(W);

if out.res > 0
    out.feas = 1;
end
```

---

## 2. Realimentação de Estados Robusta — Estabilidade Quadrática (`sinteseControleContinuoEstadosRobusto.m`)

Determina um ganho robusto constante $K$ para um sistema contínuo com incerteza politópica $\dot{x}(t) = A(\alpha)x(t) + B(\alpha)u(t)$, usando uma única matriz de Lyapunov quadrática $P = W^{-1} > 0$ comum a todos os $N$ vértices $(A_k, B_k)$:

$$WA_k^{\top} + A_kW + B_kZ + Z^{\top}B_k^{\top} \le 0, \quad W = W^{\top} \ge 0, \quad \forall k = 1, \dots, N$$

com ganho recuperado por $K = ZW^{-1}$.

```matlab
function out = sinteseControleContinuoEstadosRobusto(A,B)

N = numel(A);
nx = size(A{1},1);
nu = size(B{1},2);

W = sdpvar(nx,nx,'symmetric');
Z = sdpvar(nu,nx,'full');

LMIs = W >= 0;

for k = 1:N
    LMIs = [LMIs, W*A{k}' + A{k}*W + B{k}*Z + Z'*B{k}' <= 0];
end

sol = optimize(LMIs,[],sdpsettings('solver','sedumi','verbose',1));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;
out.P = inv(double(W));
out.K = double(Z)/double(W);

if out.res > 0
    out.feas = 1;
end
```

---

## 3. Realimentação de Estados Robusta com Variáveis de Folga (`sinteseControleContinuoEstadosRobustoFinsler.m`)

Reduz o conservadorismo da síntese robusta dissociando o ganho $K$ da matriz de Lyapunov. Adota-se uma matriz de Lyapunov dependente de parâmetros afim $P(\alpha) = \sum_{k=1}^{N} \alpha_k P_k$ (com $W_k = Y^{\top}P_k Y$), uma variável de folga comum $Y$, mudança de variáveis $Z = KY$ e um escalar de busca $\xi > 0$ (Teorema 3 da aula de Realimentação de Estados / Lema de Finsler):

$$\begin{bmatrix} A_k Y + Y^{\top}A_k^{\top} + B_k Z + Z^{\top}B_k^{\top} & * \\ W_k + \xi(A_k Y + B_k Z) - Y^{\top} & -\xi(Y + Y^{\top}) \end{bmatrix} \le 0, \quad W_k = W_k^{\top} \ge 0, \quad \forall k = 1, \dots, N$$

O ganho robusto e as matrizes vértice de Lyapunov são recuperados por $K = ZY^{-1}$ e $P_k = (Y^{\top})^{-1}W_k Y^{-1}$.

```matlab
function out = sinteseControleContinuoEstadosRobustoFinsler(A,B,xi)

N = numel(A);
nx = size(A{1},1);
nu = size(B{1},2);

for k = 1:N
    W{k} = sdpvar(nx,nx,'symmetric');
end
Y = sdpvar(nx,nx,'full');
Z = sdpvar(nu,nx,'full');

LMIs = [];

for k = 1:N
    LMIs = [LMIs, W{k} >= 0];

    TT = blkvar;
    TT(1,1) = A{k}*Y + Y'*A{k}' + B{k}*Z + Z'*B{k}';
    TT(2,1) = W{k} + xi*(A{k}*Y + B{k}*Z) - Y';
    TT(2,2) = -xi*(Y + Y');
    TT = sdpvar(TT);

    LMIs = [LMIs, TT <= 0];
end

sol = optimize(LMIs,[],sdpsettings('solver','sedumi','verbose',1));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;
out.Y = double(Y);
for k = 1:N
    out.P{k} = ( out.Y'\(double(W{k})) )/out.Y;
end
out.K = double(Z)/out.Y;

if out.res > 0
    out.feas = 1;
end
```

---

## 4. Script de Teste: Síntese por Realimentação de Estados (`testeRealimentacaoEstados.m`)

Script de teste dividido em três seções para comparar as abordagens de síntese:
1. **LTI:** Sintetiza um ganho estabilizante para um sistema aleatório de $4$ estados e $2$ entradas via `sinteseControleContinuoEstados`.
2. **Robusto (Estabilidade Quadrática):** Testa a estabilização robusta de um politopo de $4$ vértices ($n_x = 5, n_u = 3$) usando `sinteseControleContinuoEstadosRobusto`.
3. **Robusto Finsler:** Aplica a condição com variáveis de folga (`sinteseControleContinuoEstadosRobustoFinsler`) no mesmo sistema politópico utilizando o parâmetro escalar $\xi = 0.1$.

```matlab
%% LTI
clearvars
clc

A = randn(4);
B = randn(4,2);

out = sinteseControleContinuoEstados(A,B)

%% Robusto
% clearvars
% clc

rng(489759834)
for k = 1:4
    A{k} = randn(5);
    B{k} = [0 1+(2*rand(1)-1) 0;
        1+(2*rand(1)-1) 1+(2*rand(1)-1) 0;
        0 0 0;
        1+(2*rand(1)-1) 0 0;
        0 0 1+(2*rand(1)-1)];
end

out1 = sinteseControleContinuoEstadosRobusto(A,B)                  

%% Robusto Finsler
clearvars
clc

rng(489759834)
for k = 1:4
    A{k} = randn(5);
    B{k} = [0 1+(2*rand(1)-1) 0;
        1+(2*rand(1)-1) 1+(2*rand(1)-1) 0;
        0 0 0;
        1+(2*rand(1)-1) 0 0;
        0 0 1+(2*rand(1)-1)];
end

xi = .1;
out = sinteseControleContinuoEstadosRobustoFinsler(A,B,xi)                  
```