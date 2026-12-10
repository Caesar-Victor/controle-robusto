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