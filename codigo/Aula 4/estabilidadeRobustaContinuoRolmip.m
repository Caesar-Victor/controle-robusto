function out = estabilidadeRobustaContinuoRolmip(A,g)

N = numel(A);
nx = size(A{1},1);

% converter matrizes para o ROLMIP
pA = rolmipvar(A,'A',N,1);

% declarar variaveis no ROLMIP
P = rolmipvar(nx,nx,'P','symmetric',N,g);
X1 = rolmipvar(nx,nx,'X1','full',N,g);
X2 = rolmipvar(nx,nx,'X2','full',N,g);

LMIs = P >= 0;

T11 = X1*pA + pA'*X1';
T21 = P + X2*pA - X1';
T22 = -X2 - X2';

TT = [T11 T21';
    T21 T22];

LMIs = [LMIs, TT <= 0];

sol = optimize(LMIs,0,sdpsettings('verbose',1,'solver','sedumi'));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;

out.P = double(P);
out.X1 = double(X1);
out.X2 = double(X2);

if out.res > 0
    out.feas = 1;
end