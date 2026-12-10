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