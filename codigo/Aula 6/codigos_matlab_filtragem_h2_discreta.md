# Códigos MATLAB — Síntese de Filtro $\mathcal{H}_2$ (Caso Discreto)

**Disciplina:** PTC5920 - Controle de Sistemas Dinâmicos via Otimização  
**Ferramentas:** YALMIP (`sdpvar`, `blkvar`, `optimize`) e SeDuMi / MOSEK

---

## 1. Síntese de Filtro $\mathcal{H}_2$ de Ordem Completa — Caso Discreto Primal (`filtroH2Discreto.m`)

Implementa o **Lema 7** (aula de *Estimação e Filtragem*) para projetar um filtro linear invariante no tempo de ordem completa ($n_f = n_x$) para o sistema discreto:
$$x(k+1) = Ax(k) + Bw(k)$$
$$y(k) = C_y x(k) + D_y w(k)$$
$$z(k) = C_z x(k)$$
(assumindo $D_z = 0$ e $D_f = 0$).

O algoritmo resolve o problema de otimização com variáveis simétricas $X, Z, M$ e matrizes completas $G, L, F$:
$$\min \mu^2$$
$$\text{sujeito a:} \quad \mu^2 \ge \text{Tr}(M)$$
$$\begin{bmatrix} M & * & * \\ ZB & Z & * \\ XB + LD_y & Z & X \end{bmatrix} \ge 0$$
$$\begin{bmatrix} -Z & * & * & * & * \\ -Z & -X & * & * & * \\ ZA & ZA & -Z & * & * \\ XA + LC_y + G & XA + LC_y & -Z & -X & * \\ C_z - F & C_z & 0 & 0 & -I \end{bmatrix} \le 0$$

Para recuperar as matrizes de realização do filtro $(A_f, B_f, C_f)$, adota-se $Y = Z^{-1}$ e escolhe-se $U = I_{n_x}$ e $V = I_{n_x} - XY$ de modo a satisfazer a identidade $XY + U^{\top}V = I$:
$$A_f = (U^{\top})^{-1} G (VZ)^{-1}, \quad B_f = (U^{\top})^{-1} L, \quad C_f = F (VZ)^{-1}$$

```matlab
function out = filtroH2Discreto(A,B,Cy,Dy,Cz,options)

arguments
    A
    B
    Cy
    Dy
    Cz
    options.h2 = 0;
    options.verbose = 1;
    options.solver = 'sedumi';
end

nx = size(A,1);
nw = size(B,2);
ny = size(Cy,1);
nz = size(Cz,1);

X = sdpvar(nx,nx,'symmetric');
Z = sdpvar(nx,nx,'symmetric');
M = sdpvar(nw,nw,'symmetric');

G = sdpvar(nx,nx,'full');
L = sdpvar(nx,ny,'full');
F = sdpvar(nz,nx,'full');

if options.h2 ~= 0
    mu = options.h2*options.h2;
else
    mu = sdpvar;
end

LMIs = mu >= trace(M);

% condicao do traco
TT = blkvar;
TT(1,1) = M;
TT(2,1) = Z*B;
TT(3,1) = X*B + L*Dy;
TT(2,2) = Z;
TT(3,2) = Z;
TT(3,3) = X;
TT = sdpvar(TT);

LMIs = [LMIs, TT >= 0];

% condicao do gramiano
TT = blkvar;
TT(1,1) = -Z;
TT(2,1) = -Z;
TT(3,1) = Z*A;
TT(4,1) = X*A + L*Cy + G;
TT(5,1) = Cz - F;
TT(2,2) = -X;
TT(3,2) = Z*A;
TT(4,2) = X*A + L*Cy;
TT(5,2) = Cz;
TT(3,3) = -Z;
TT(4,3) = -Z;
TT(4,4) = -X;
TT(5,5) = -eye(nz);
TT = sdpvar(TT);

LMIs = [LMIs, TT <= 0];

sol = optimize(LMIs,mu,sdpsettings('verbose',options.verbose,'solver',options.solver));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;

out.h2 = sqrt(double(mu));
Z = double(Z);
out.Y = inv(Z);
out.X = double(X);
out.M = double(M);

% svd(eye(nx) - out.X*out.Y);       % escolha possivel
U = eye(nx);
V = eye(nx) - out.X*out.Y;

out.Af = (U'\double(G))/(V*Z);
out.Bf = U'\double(L);
out.Cf = double(F)/(V*Z);

out.U = U;
out.V = V;

if out.res > 0
    out.feas = 1;
end
```

---

## 2. Script de Teste: Filtro $\mathcal{H}_2$ Discreto (`testeFiltro.m`)

Gera um sistema linear discreto aleatório estável (Schur, com autovalores escalonados para dentro do círculo unitário por meio de $A / (1.2 \max|\lambda_i(A)|)$) de ordem $n_x = 4$, com $n_w = 3$ entradas de ruído, $n_y = 2$ saídas medidas e $n_z = 3$ saídas de desempenho, testando a factibilidade do filtro $\mathcal{H}_2$ para um custo garantido alvo de $\mu = 4.2324$ utilizando o solver MOSEK.

```matlab
% sistema
rng(15684685)
A = randn(4,4);
maxEig = max(abs(eig(A)));
A = A/(1.2*maxEig);

B = randn(4,3);
Cy = randn(2,4);
Dy = randn(2,3);
Cz = randn(3,4);

out = filtroH2Discreto(A,B,Cy,Dy,Cz,"solver","mosek","h2",4.2324)
```