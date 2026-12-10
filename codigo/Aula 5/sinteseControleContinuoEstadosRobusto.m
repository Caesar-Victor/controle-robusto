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