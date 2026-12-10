function [h, eta] = ts_pertinencias(x, par, etaLim)
%TS_PERTINENCIAS Funções de pertinência h_i(x) do modelo TS do pêndulo
%   [h, eta] = ts_pertinencias(x, par, etaLim) retorna h (16x1), com
%   h_i >= 0 e sum(h) = 1, na mesma ordenação de pendulo_ts.m:
%       i = 1 + 8*i1 + 4*i2 + 2*i3 + i4,   h_i = w^1_{i1} w^2_{i2} w^3_{i3} w^4_{i4}
%   As premissas são saturadas em etaLim para que h continue sendo uma
%   combinação convexa fora de Omega (onde o modelo deixa de ser exato).
%#codegen

M = par(1); m = par(2); l = par(4); I = par(5);
J  = I + m*l^2;
x3 = x(3);
x4 = x(4);

Delta = (M+m)*J - (m*l*cos(x3))^2;
if abs(x3) < 1e-6
    s = 1 - x3^2/6;            % sin(x3)/x3 por série perto de zero
else
    s = sin(x3)/x3;
end
eta = [1/Delta; cos(x3); s; x4*sin(x3)];

etaC = min(max(eta, etaLim(:,1)), etaLim(:,2));
w1   = (etaC - etaLim(:,1)) ./ (etaLim(:,2) - etaLim(:,1));
w0   = 1 - w1;

nP = 4;
h  = zeros(16,1);
for i = 1:16
    hi = 1;
    for j = 1:nP
        if bitget(i-1, nP-j+1) == 1
            hi = hi*w1(j);
        else
            hi = hi*w0(j);
        end
    end
    h(i) = hi;
end
end
