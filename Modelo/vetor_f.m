function [f] = vetor_f(xp,R)
[d_BC1,dAB,dCA,m,beta,I] = parametros();


W_IB = [xp(4);xp(5);xp(6)];



%matrizes de rotacao

R_IB = R{1};
R_C2 = R{2};
R_C3 = R{3};
R_C4 = R{4};
R_C5 = R{5};


W_C2C2 = xp(7)*a_i(2,beta);
W_C3C3 = xp(8)*a_i(3,beta);
W_C4C4 = xp(9)*a_i(4,beta);
W_C5C5 = xp(10)*a_i(5,beta);
%vetores unitarios

%massas
m1 = m(1);
m2 = m(2);
m3 = m(3);
m4 = m(4);
m5 = m(5);
%Tensores de inercia
I1 = I{1};
I2 = I{2};
I3 = I{3};
I4 = I{4};
I5 = I{5};


%distancias do frame Ai ate os centros de massa Ci
d_A2C2 = dCA{1};
d_A3C3 = dCA{2};
d_A4C4 = dCA{3};
d_A5C5 = dCA{4};

%Posições dos centros de massas em relação ao referencial B
p_BC2 = p_B_Ci(dCA{1},dAB{1},R_C2);
p_BC3 = p_B_Ci(dCA{2},dAB{2},R_C3);
p_BC4 = p_B_Ci(dCA{3},dAB{3},R_C4);
p_BC5 = p_B_Ci(dCA{4},dAB{4},R_C5);

%Velocidade dos centros de massas em relação ao referencial B
v_BC2 = v_B_Ci(W_C2C2,dCA{1},R_C2);
v_BC3 = v_B_Ci(W_C3C3,dCA{2},R_C3);
v_BC4 = v_B_Ci(W_C4C4,dCA{3},R_C4);
v_BC5 = v_B_Ci(W_C5C5,dCA{4},R_C5);


%-----------f(x)----------------
%f(x) = [f_vib;fwib;f_a2f_a3;f_a4;f_a5]


f_vib1 = -m1*R_IB*S(W_IB)*S(W_IB)*d_BC1;
f_vib2 = -m2*(R_IB*S(W_IB)*S(W_IB)*p_BC2+2*R_IB*S(W_IB)*v_BC2+R_IB*R_C2*S(W_C2C2)*S(W_C2C2)*d_A2C2);
f_vib3 = -m3*(R_IB*S(W_IB)*S(W_IB)*p_BC3+2*R_IB*S(W_IB)*v_BC3+R_IB*R_C3*S(W_C3C3)*S(W_C3C3)*d_A3C3);
f_vib4 = -m4*(R_IB*S(W_IB)*S(W_IB)*p_BC4+2*R_IB*S(W_IB)*v_BC4+R_IB*R_C4*S(W_C4C4)*S(W_C4C4)*d_A4C4);
f_vib5 = -m5*(R_IB*S(W_IB)*S(W_IB)*p_BC5+2*R_IB*S(W_IB)*v_BC5+R_IB*R_C5*S(W_C5C5)*S(W_C5C5)*d_A5C5);

f_vib = f_vib1+f_vib2+f_vib3+f_vib4+f_vib5;


f_wib2 =  m2*S(S(W_IB)*S(W_IB)*p_BC2+2*S(W_IB)*v_BC2+R_C2*S(W_C2C2)*S(W_C2C2)*d_A2C2)*p_BC2 +R_C2*I2*S(W_C2C2)*R_C2'*W_IB-R_C2*S(R_C2'*W_IB+W_C2C2)*I2*(R_C2'*W_IB+W_C2C2);
f_wib3 =  m3*S(S(W_IB)*S(W_IB)*p_BC3+2*S(W_IB)*v_BC3+R_C3*S(W_C3C3)*S(W_C3C3)*d_A3C3)*p_BC3 +R_C3*I3*S(W_C3C3)*R_C3'*W_IB-R_C3*S(R_C3'*W_IB+W_C3C3)*I3*(R_C3'*W_IB+W_C3C3);
f_wib4 =  m4*S(S(W_IB)*S(W_IB)*p_BC4+2*S(W_IB)*v_BC4+R_C4*S(W_C4C4)*S(W_C4C4)*d_A4C4)*p_BC4 +R_C4*I4*S(W_C4C4)*R_C4'*W_IB-R_C4*S(R_C4'*W_IB+W_C4C4)*I4*(R_C4'*W_IB+W_C4C4);
f_wib5 =  m5*S(S(W_IB)*S(W_IB)*p_BC5+2*S(W_IB)*v_BC5+R_C5*S(W_C5C5)*S(W_C5C5)*d_A5C5)*p_BC5 +R_C5*I5*S(W_C5C5)*R_C5'*W_IB-R_C5*S(R_C5'*W_IB+W_C5C5)*I5*(R_C5'*W_IB+W_C5C5);
f_wib6 =  S(m1*S(W_IB)*S(W_IB)*d_BC1)*d_BC1;
f_wib =  -S(W_IB)*I1*W_IB+f_wib2+f_wib3+f_wib4+f_wib5+f_wib6;

f_a2 = m2*S(R_C2'*S(W_IB)*S(W_IB)*p_BC2+2*R_C2'*S(W_IB)*v_BC2+S(W_C2C2)*S(W_C2C2)*d_A2C2)*d_A2C2+I2*S(W_C2C2)*R_C2'*W_IB-S(R_C2'*W_IB+W_C2C2)*I2*(R_C2'*W_IB+W_C2C2);
f_a2 = a_i(2,beta)'*f_a2;

f_a3 = m3*S(R_C3'*S(W_IB)*S(W_IB)*p_BC3+2*R_C3'*S(W_IB)*v_BC3+S(W_C3C3)*S(W_C3C3)*d_A3C3)*d_A3C3+I3*S(W_C3C3)*R_C3'*W_IB-S(R_C3'*W_IB+W_C3C3)*I3*(R_C3'*W_IB+W_C3C3);
f_a3 = a_i(3,beta)'*f_a3;

f_a4 = m4*S(R_C4'*S(W_IB)*S(W_IB)*p_BC4+2*R_C4'*S(W_IB)*v_BC4+S(W_C4C4)*S(W_C4C4)*d_A4C4)*d_A4C4+I4*S(W_C4C4)*R_C4'*W_IB-S(R_C4'*W_IB+W_C4C4)*I4*(R_C4'*W_IB+W_C4C4);
f_a4 = a_i(4,beta)'*f_a4;

f_a5 = m5*S(R_C5'*S(W_IB)*S(W_IB)*p_BC5+2*R_C5'*S(W_IB)*v_BC5+S(W_C5C5)*S(W_C5C5)*d_A5C5)*d_A5C5+I5*S(W_C5C5)*R_C5'*W_IB-S(R_C5'*W_IB+W_C5C5)*I5*(R_C5'*W_IB+W_C5C5);
f_a5 = a_i(5,beta)'*f_a5;

f = [f_vib;f_wib;f_a2;f_a3;f_a4;f_a5];
end