function [B] = Matriz_B(R)

%u = [f2,f3,f4,f5,t2,t3,t4,t5]
%parametros da aeronave
[d_BC1,dAB,dCA,m,beta,I] = parametros();

%matrizes de rotacao

R_IB = R{1};
R_C2 = R{2};
R_C3 = R{3};
R_C4 = R{4};
R_C5 = R{5};

%Wn = [1,0,-sin(eta(2));0,cos(eta(1)),sin(eta(1))*cos(eta(2));0,-sin(eta(1)),cos(eta(1))*cos(eta(2))];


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


%parametros dos troAues das helices
k = 1.7*10^-7;
b = 9.5*10^-6;
k2 = (k/b);
k3 = -(k/b);
k4 = (k/b);
k5 = -(k/b);
%matriz identidade
Id = eye(3);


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


%massa total
m = (m1+m2+m3+m4+m5)*Id;
%forças
Fp2 = az;
Fp3 = az;
Fp4 = az;
Fp5 = az;

Fp2_B = R_C2*Fp2;
Fp3_B = R_C3*Fp3;
Fp4_B = R_C4*Fp4;
Fp5_B = R_C5*Fp5;

Fp2_I = R_IB*R_C2*Fp2;
Fp3_I = R_IB*R_C3*Fp3;
Fp4_I = R_IB*R_C4*Fp4;
Fp5_I = R_IB*R_C5*Fp5;


%Torques
Tp2 = a_i(2,beta)'*S(d_A2C2)*Fp2;
Tp3 = a_i(3,beta)'*S(d_A3C3)*Fp3;
Tp4 = a_i(4,beta)'*S(d_A4C4)*Fp4;
Tp5 = a_i(5,beta)'*S(d_A5C5)*Fp5;

Tp2_B = S(p_BC2)*Fp2_B;
Tp3_B = S(p_BC3)*Fp3_B;
Tp4_B = S(p_BC4)*Fp4_B;
Tp5_B = S(p_BC5)*Fp5_B;

Tf2 = a_i(2,beta)'*k2*az;
Tf3 = a_i(3,beta)'*k3*az;
Tf4 = a_i(4,beta)'*k4*az;
Tf5 = a_i(5,beta)'*k5*az;

Tf2_B = R_C2*k2*az;
Tf3_B = R_C3*k3*az;
Tf4_B = R_C4*k4*az;
Tf5_B = R_C5*k5*az;

T2 = a_i(2,beta)'*ay;
T3 = a_i(3,beta)'*ay;
T4 = a_i(4,beta)'*ay;
T5 = a_i(5,beta)'*ay;


B11 = Fp2_I(1);
B12 = Fp3_I(1);
B13 = Fp4_I(1);
B14 = Fp5_I(1);
B15 = 0;
B16 = 0;
B17 = 0;
B18 = 0;

B21 = Fp2_I(2);
B22 = Fp3_I(2);
B23 = Fp4_I(2);
B24 = Fp5_I(2);
B25 = 0;
B26 = 0;
B27 = 0;
B28 = 0;

B31 = Fp2_I(3);
B32 = Fp3_I(3);
B33 = Fp4_I(3);
B34 = Fp5_I(3);
B35 = 0;
B36 = 0;
B37 = 0;
B38 = 0;

B41 = Tp2_B(1)+Tf2_B(1);
B42 = Tp3_B(1)+Tf3_B(1);
B43 = Tp4_B(1)+Tf4_B(1);
B44 = Tp5_B(1)+Tf5_B(1);
B45 = 0;
B46 = 0;
B47 = 0;
B48 = 0;

B51 = Tp2_B(2)+Tf2_B(2);
B52 = Tp3_B(2)+Tf3_B(2);
B53 = Tp4_B(2)+Tf4_B(2);
B54 = Tp5_B(2)+Tf5_B(2);
B55 = 0;
B56 = 0;
B57 = 0;
B58 = 0;

B61 = Tp2_B(3)+Tf2_B(3);
B62 = Tp3_B(3)+Tf3_B(3);
B63 = Tp4_B(3)+Tf4_B(3);
B64 = Tp5_B(3)+Tf5_B(3);
B65 = 0;
B66 = 0;
B67 = 0;
B68 = 0;

B71 = Tp2+Tf2;
B72 = 0;
B73 = 0;
B74 = 0;
B75 = T2;
B76 = 0;
B77 = 0;
B78 = 0;

B81 = 0;
B82 = Tp3+Tf3;
B83 = 0;
B84 = 0;
B85 = 0;
B86 = T3;
B87 = 0;
B88 = 0;

B91 = 0;
B92 = 0;
B93 = Tp4+Tf4;
B94 = 0;
B95 = 0;
B96 = 0;
B97 = T4;
B98 = 0;

B101 = 0;
B102 = 0;
B103 = 0;
B104 = Tp5+Tf5;
B105 = 0;
B106 = 0;
B107 = 0;
B108 = T5;

B = [B11,B12,B13,B14,B15,B16,B17,B18;
     B21,B22,B23,B24,B25,B26,B27,B28;
     B31,B32,B33,B34,B35,B36,B37,B38;
     B41,B42,B43,B44,B45,B46,B47,B48;
     B51,B52,B53,B54,B55,B56,B57,B58;
     B61,B62,B63,B64,B65,B66,B67,B68;
     B71,B72,B73,B74,B75,B76,B77,B78;
     B81,B82,B83,B84,B85,B86,B87,B88;
     B91,B92,B93,B94,B95,B96,B97,B98;
     B101,B102,B103,B104,B105,B106,B107,B108];
end

