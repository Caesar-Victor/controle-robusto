function out = estabilidadeRobusta(A)

N = numel(A);
nx = size(A{1},1);

% variaveis de otimizacao
for k = 1:N
    P{k} = sdpvar(nx,nx,'symmetric');
    X1{k} = sdpvar(nx,nx,'full');
    X2{k} = sdpvar(nx,nx,'full');
end

LMIs = [];

% condicao de positividade da P
for k = 1:N
    LMIs = [LMIs, P{k} >= 0];
end

% condicao de estabilidade dos vertices
for k = 1:N
    TT = blkvar;
    TT(1,1) = X1{k}*A{k} + A{k}'*X1{k}';
    TT(2,1) = P{k} + X2{k}*A{k} - X1{k}';
    TT(2,2) = - X2{k} - X2{k}';
    TT = sdpvar(TT);

    LMIs = [LMIs, TT <= 0];
end

% condicao para o produto 'cruzado' entre vertices
for k = 1:N-1
    for l = k+1:N
        TT = blkvar;
        TT(1,1) = X1{k}*A{l} + A{l}'*X1{k}' + X1{l}*A{k} + A{k}'*X1{l}';
        TT(2,1) = P{k} + P{l} + X2{k}*A{l} + X2{l}*A{k} - X1{k}' - X1{l}';
        TT(2,2) = - X2{k} - X2{k}' - X2{l} - X2{l}';
        TT = sdpvar(TT);

        LMIs = [LMIs, TT <= 0];
    end
end

sol = optimize(LMIs,0,sdpsettings('verbose',1,'solver','sedumi'));

out.feas = 0;
out.res = min(checkset(LMIs));
out.sol = sol;

for k = 1:N
    out.P{k} = double(P{k});
    out.X1{k} = double(X1{k});
    out.X2{k} = double(X2{k});
end

if out.res > 0
    out.feas = 1;
end