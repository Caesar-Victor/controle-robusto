function dx = pendulo_dinamica(x, F, par)
%PENDULO_DINAMICA Modelo não linear do pêndulo invertido sobre carrinho
%   dx = pendulo_dinamica(x, F, par), com x = [x; dx; theta; dtheta].
%#codegen

M = par(1); m = par(2); b = par(3); l = par(4); I = par(5); g = par(6);
J  = I + m*l^2;
x2 = x(2); x3 = x(3); x4 = x(4);

Delta = (M+m)*J - (m*l*cos(x3))^2;
Fe    = F - b*x2 + m*l*x4^2*sin(x3);

dx = [x2;
      (J*Fe - m^2*l^2*g*sin(x3)*cos(x3))/Delta;
      x4;
      ((M+m)*m*g*l*sin(x3) - m*l*cos(x3)*Fe)/Delta];
end
