function [v_p2,v_p3,v_p4,v_p5] = v_propeller(R,xp)
[d_BC1,dAB,dCA,m,beta,I] = parametros();
d_A2P2 = [0;0;0.1];
R_IB = R{1};
R_C2 = R{2};
R_C3 = R{3};
R_C4 = R{4};
R_C5 = R{5};
W_IB = [xp(4);xp(5);xp(6)];
V_IB = [xp(1);xp(2);xp(3)];
W_C2C2 = xp(7)*a_i(2,beta);
W_C3C3 = xp(8)*a_i(3,beta);
W_C4C4 = xp(9)*a_i(4,beta);
W_C5C5 = xp(10)*a_i(5,beta);
d_BA2 = dAB{1};
d_BA3 = dAB{2};
d_BA4 = dAB{3};
d_BA5 = dAB{4};
v_p2 = R_IB * S(W_IB) * d_BA2 + R_IB * S(W_IB) * R_C2 * d_A2P2 + R_IB * R_C2 * S(W_C2C2) * d_A2P2 + V_IB;
v_p3 = R_IB * S(W_IB) * d_BA3 + R_IB * S(W_IB) * R_C3 * d_A3P3 + R_IB * R_C3 * S(W_C3C3) * d_A3P3 + V_IB;
v_p4 = R_IB * S(W_IB) * d_BA4 + R_IB * S(W_IB) * R_C4 * d_A4P4 + R_IB * R_C4 * S(W_C4C4) * d_A4P4 + V_IB;
v_p5 = R_IB * S(W_IB) * d_BA5 + R_IB * S(W_IB) * R_C5 * d_A5P5 + R_IB * R_C5 * S(W_C5C5) * d_A5P5 + V_IB;

end

