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