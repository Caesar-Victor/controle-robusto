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
