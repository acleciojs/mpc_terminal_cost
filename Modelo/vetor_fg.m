function [f] = vetor_fg(R)

%estados do sistema x = [x,y,z,p,A,r,alpha2,alpha3,alpha4,alpha5]
[d_BC1,dAB,dCA,m,beta,I] = parametros();

%matrizes de rotacao

R_IB = R{1};
R_C2 = R{2};
R_C3 = R{3};
R_C4 = R{4};
R_C5 = R{5};

%vetores unitarios
ay = [0;1;0];
az = [0;0;1];
%Barvidade
g = -9.87;
%massas
m1 = m(1);
m2 = m(2);
m3 = m(3);
m4 = m(4);
m5 = m(5);


Fg1_I = g*m1*az;
Fg2_I = g*m2*az;
Fg3_I = g*m3*az;
Fg4_I = g*m4*az;
Fg5_I = g*m5*az;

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





f_vib1 = Fg1_I;
f_vib2 = Fg2_I;
f_vib3 = Fg3_I;
f_vib4 = Fg4_I;
f_vib5 = Fg5_I;

f_vib = f_vib1+f_vib2+f_vib3+f_vib4+f_vib5;


f_wib2 =  S(-R_IB'*Fg2_I)*p_BC2;
f_wib3 =  S(-R_IB'*Fg3_I)*p_BC3; 
f_wib4 =  S(-R_IB'*Fg4_I)*p_BC4;
f_wib5 =  S(-R_IB'*Fg5_I)*p_BC5;
f_wib6 =  S(-R_IB'*Fg1_I)*d_BC1;
f_wib =  f_wib2+f_wib3+f_wib4+f_wib5+f_wib6;

f_a2 = S(-R_C2'*R_IB'*Fg2_I)*d_A2C2;
f_a2 = a_i(2,beta)'*f_a2;

f_a3 = S(-R_C3'*R_IB'*Fg3_I)*d_A3C3;
f_a3 = a_i(3,beta)'*f_a3;

f_a4 = S(-R_C4'*R_IB'*Fg4_I)*d_A4C4;
f_a4 = a_i(4,beta)'*f_a4;

f_a5 = S(-R_C5'*R_IB'*Fg5_I)*d_A5C5;
f_a5 = a_i(5,beta)'*f_a5;

f = [f_vib;f_wib;f_a2;f_a3;f_a4;f_a5];
end

