function [B_air] = Matriz_B_air_euler(x,xp)
%u = [f2,f3,f4,f5,t2,t3,t4,t5]
%parametros da aeronave
[d_BC1,dAB,dCA,m,beta,I] = parametros();
[p,sigma,c_dc,c_da,c_dr,d_BF,d_CRB,d_CLB,d_WRB,d_WLB,d_A4VL,d_A5VR,S_F,S_C,S_W,S_V] = parametros_aerodinamicos();
%matrizes de rotacao
alphas = [x(7),x(8),x(9),x(10)];
d_alphas = [xp(7),xp(8),xp(9),xp(10)];
pos = [x(1);x(2);x(3)];
V_IB = [xp(1);xp(2);xp(3)];
eta = [x(4);x(5);x(6)];
d_eta = [x(4);x(5);x(6)];
Wn = [1,0,-sin(eta(2));0,-cos(eta(1)),sin(eta(1))*cos(eta(2));0,-sin(eta(1)),cos(eta(1))*cos(eta(2))];
W_IB = Wn*d_eta;
R_IB = matrix_R_BI(eta);
R_C2 = matrix_R_AnB(alphas,beta,2);
R_C3 = matrix_R_AnB(alphas,beta,3);
R_C4 = matrix_R_AnB(alphas,beta,4);
R_C5 = matrix_R_AnB(alphas,beta,5);
R_IWL = R_IB*Rotacao(sigma,'x');
R_IWR = R_IB*Rotacao(-sigma,'x');
R_IVR = R_IB*R_C4*Rotacao(-pi/2,'y');
R_IVL = R_IB*R_C5*Rotacao(-pi/2,'y');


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

W_IB = [xp(4);xp(5);xp(6)];
V_IB = [xp(1);xp(2);xp(3)];
delta = [0;0;0];
%Acelera��es dos tilts

W_C4C4 = xp(9)*a_i(4,beta);
W_C5C5 = xp(10)*a_i(5,beta);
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
%poscioes VL VR
p_BV4 = p_B_Vi(d_A4VL,dAB{3},R_C4);
p_BV5 = p_B_Vi(d_A5VR,dAB{4},R_C5);
%velocidade do;s centros aerodinamicos
v_IF  = v_I_N(R_IB,d_BF,V_IB,W_IB);
v_ICR = v_I_N(R_IB,d_CRB,V_IB,W_IB);
v_ICL = v_I_N(R_IB,d_CLB,V_IB,W_IB);
v_IWR = v_I_N(R_IB,d_WRB,V_IB,W_IB);
v_IWL = v_I_N(R_IB,d_WLB,V_IB,W_IB);
v_IVL = v_I_Vi(p_BV4,V_IB,W_IB,W_C4C4,R_C4,R_IB);
v_IVR = v_I_Vi(p_BV5,V_IB,W_IB,W_C5C5,R_C5,R_IB);
% Componentes relative wind
x1 = R_IB'*(v_IF-delta);
u_F = x1(1);
v_F = x1(2);
w_F = x1(3);
x2 = R_IB'*(v_ICR-delta);
u_CR = x2(1);
v_CR = x2(2);
w_CR = x2(3);
x3 = R_IB'*(v_ICL-delta);
u_CL = x3(1);
v_CL = x3(2);
w_CL = x3(3);
x4 = R_IWR'*(v_IWR-delta);
u_WR = x4(1);
v_WR = x4(2);
w_WR = x4(3);
x5 = R_IWL'*(v_IWL-delta);
u_WL = x5(1);
v_WL = x5(2);
w_WL = x5(3);
x6 = R_IVR'*(v_IVR-delta);
u_VR = x6(1);
v_VR = x6(2);
w_VR = x6(3);
x7 = R_IVL'*(v_IVL-delta);
u_VL = x7(1);
v_VL = x7(2);
w_VL = x7(3);
% The magnitude of the relative wind
v_Fxz = sqrt(w_F^2+u_F^2);
v_Fxy = sqrt(v_F^2+u_F^2);

v_CRxz = sqrt(w_CR^2+u_CR^2);
v_CRxy = sqrt(v_CR^2+u_CR^2);

v_CLxz = sqrt(w_CL^2+u_CL^2);
v_CLxy = sqrt(v_CL^2+u_CL^2);

v_WRxz = sqrt(w_WR^2+u_WR^2);
v_WRxy = sqrt(v_WR^2+u_WR^2);

v_WLxz = sqrt(w_WL^2+u_WL^2);
v_WLxy = sqrt(v_WL^2+u_WL^2);

v_VRxz = sqrt(w_VR^2+u_VR^2);
v_VRxy = sqrt(v_VR^2+u_VR^2);

v_VLxz = sqrt(w_VL^2+u_VL^2);
v_VLxy = sqrt(v_VL^2+u_VL^2);
%Orientation of the relative wind
alpha_Fxz = atan2(w_F,u_F);
beta_Fxy = atan2(v_F,u_F);

alpha_CRxz = atan2(w_CR,u_CR);
beta_CRxy = atan2(v_CR,u_CR);

alpha_CLxz = atan2(w_CL,u_CL);
beta_CLxy = atan2(v_CL,u_CL);

alpha_WRxz = atan2(w_WR,u_WR);
beta_WRxy = atan2(v_WR,u_WR);

alpha_WLxz = atan2(w_WL,u_WL);
beta_WLxy = atan2(v_WL,u_WL);

alpha_VRxz = atan2(w_VR,u_VR);
beta_VRxy = atan2(v_VR,u_VR);

alpha_VLxz = atan2(w_VL,u_VL);
beta_VLxy = atan2(v_VL,u_VL);
%The aerodynamic pressure
k_Fxz = 0.5*p*v_Fxz^2;
k_Fxy = 0.5*p*v_Fxy^2;

k_CLxz = 0.5*p*v_CLxz^2;
k_CLxy = 0.5*p*v_CLxy^2;

k_CRxz = 0.5*p*v_CRxz^2;
k_CRxy = 0.5*p*v_CRxy^2;

k_WLxz = 0.5*p*v_WLxz^2;
k_WLxy = 0.5*p*v_WLxy^2;

k_WRxz = 0.5*p*v_WRxz^2;
k_WRxy = 0.5*p*v_WRxy^2;

k_VLxz = 0.5*p*v_VLxz^2;
k_VLxy = 0.5*p*v_VLxy^2;

k_VRxz = 0.5*p*v_VRxz^2;
k_VRxy = 0.5*p*v_VRxy^2;
%vetores unitarios
ax = [1;0;0];
ay = [0;1;0];
az = [0;0;1];
% Matrizes de rota��o
R_alphaF  = Rotacao(-alpha_Fxz,'y');
R_betaF   = Rotacao(-beta_Fxy,'z'); 
R_alphaCR = Rotacao(-alpha_CRxz,'y'); 
R_alphaCL = Rotacao(-alpha_CLxz,'y'); 
R_alphaWR = Rotacao(-alpha_WRxz,'y'); 
R_alphaWL = Rotacao(-alpha_WLxz,'y');
R_x_sigma = Rotacao(sigma,'x');
R_x_sigma_inv = Rotacao(-sigma,'x');

k_delta_CR = R_IB*R_alphaCR*k_CRxz*S_C*c_dc*az;
k_delta_CL = R_IB*R_alphaCL*k_CLxz*S_C*c_dc*az;
k_delta_WR = R_IB*R_x_sigma_inv*R_alphaWR*k_WRxz*S_W*c_da*az;
k_delta_WL = R_IB*R_x_sigma*R_alphaWL*k_WLxz*S_W*c_da*az;
k_delta_VR = R_IB*R_C5*Rotacao(-pi/2,'y')*k_VRxz*S_V*c_dr*ay;
k_delta_VL = R_IB*R_C4*Rotacao(-pi/2,'y')*k_VLxz*S_V*c_dr*ay;

tau_k_delta_CR = S(d_CRB)*R_IB'*k_delta_CR;
tau_k_delta_CL = S(d_CLB)*R_IB'*k_delta_CL;
tau_k_delta_WR = S(d_WRB)*R_IB'*k_delta_WR;
tau_k_delta_WL = S(d_WLB)*R_IB'*k_delta_WL;
tau_k_delta_VR = S(p_BV5)*R_IB'*k_delta_VR;
tau_k_delta_VL = S(p_BV4)*R_IB'*k_delta_VL;

tau_k_delta_VR_a = a_i(5,beta)'*S(d_A5VR)*Rotacao(-pi/2,'y')*k_VRxz*S_V*c_dr*ay;
tau_k_delta_VL_a = a_i(4,beta)'*S(d_A4VL)*Rotacao(-pi/2,'y')*k_VLxz*S_V*c_dr*ay;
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
B19 = k_delta_CR(1);
B110 = k_delta_CL(1);
B111 = k_delta_WR(1);
B112 = k_delta_WL(1);
B113 = k_delta_VR(1);
B114 = k_delta_VL(1);

B21 = Fp2_I(2);
B22 = Fp3_I(2);
B23 = Fp4_I(2);
B24 = Fp5_I(2);
B25 = 0;
B26 = 0;
B27 = 0;
B28 = 0;
B29 =  k_delta_CR(2);
B210 = k_delta_CL(2);
B211 = k_delta_WR(2);
B212 = k_delta_WL(2);
B213 = k_delta_VR(2);
B214 = k_delta_VL(2);

B31 = Fp2_I(3);
B32 = Fp3_I(3);
B33 = Fp4_I(3);
B34 = Fp5_I(3);
B35 = 0;
B36 = 0;
B37 = 0;
B38 = 0;
B39 =  k_delta_CR(3);
B310 = k_delta_CL(3);
B311 = k_delta_WR(3);
B312 = k_delta_WL(3);
B313 = k_delta_VR(3);
B314 = k_delta_VL(3);


B41 = Tp2_B(1)+Tf2_B(1);
B42 = Tp3_B(1)+Tf3_B(1);
B43 = Tp4_B(1)+Tf4_B(1);
B44 = Tp5_B(1)+Tf5_B(1);
B45 = 0;
B46 = 0;
B47 = 0;
B48 = 0;
B49 =  tau_k_delta_CR(1);
B410 = tau_k_delta_CL(1);
B411 = tau_k_delta_WR(1);
B412 = tau_k_delta_WL(1);
B413 = tau_k_delta_VR(1);
B414 = tau_k_delta_VL(1);

B51 = Tp2_B(2)+Tf2_B(2);
B52 = Tp3_B(2)+Tf3_B(2);
B53 = Tp4_B(2)+Tf4_B(2);
B54 = Tp5_B(2)+Tf5_B(2);
B55 = 0;
B56 = 0;
B57 = 0;
B58 = 0;
B59 =  tau_k_delta_CR(2);
B510 = tau_k_delta_CL(2);
B511 = tau_k_delta_WR(2);
B512 = tau_k_delta_WL(2);
B513 = tau_k_delta_VR(2);
B514 = tau_k_delta_VL(2);


B61 = Tp2_B(3)+Tf2_B(3);
B62 = Tp3_B(3)+Tf3_B(3);
B63 = Tp4_B(3)+Tf4_B(3);
B64 = Tp5_B(3)+Tf5_B(3);
B65 = 0;
B66 = 0;
B67 = 0;
B68 = 0;
B69 =  tau_k_delta_CR(3);
B610 = tau_k_delta_CL(3);
B611 = tau_k_delta_WR(3);
B612 = tau_k_delta_WL(3);
B613 = tau_k_delta_VR(3);
B614 = tau_k_delta_VL(3);


B71 = Tp2+Tf2;
B72 = 0;
B73 = 0;
B74 = 0;
B75 = T2;
B76 = 0;
B77 = 0;
B78 = 0;
B79 = 0;
B710 = 0;
B711 = 0;
B712 = 0;
B713 = 0;
B714 = 0;

B81 = 0;
B82 = Tp3+Tf3;
B83 = 0;
B84 = 0;
B85 = 0;
B86 = T3;
B87 = 0;
B88 = 0;
B89 = 0;
B810 = 0;
B811 = 0;
B812 = 0;
B813 = 0;
B814 = 0;

B91 = 0;
B92 = 0;
B93 = Tp4+Tf4;
B94 = 0;
B95 = 0;
B96 = 0;
B97 = T4;
B98 = 0;
B99 = 0;
B910 = 0;
B911 = 0;
B912 = 0;
B913 = 0;
B914 =  tau_k_delta_VL_a;

B101 = 0;
B102 = 0;
B103 = 0;
B104 = Tp5+Tf5;
B105 = 0;
B106 = 0;
B107 = 0;
B108 = T5;
B109 = 0;
B1010 = 0;
B1011 = 0;
B1012 = 0;
B1013 = tau_k_delta_VR_a;
B1014 = 0;

B_air = [B11,B12,B13,B14,B15,B16,B17,B18,B19,B110,B111,B112,B113,B114;
         B21,B22,B23,B24,B25,B26,B27,B28,B29,B210,B211,B212,B213,B214;
         B31,B32,B33,B34,B35,B36,B37,B38,B39,B310,B311,B312,B313,B314;
         B41,B42,B43,B44,B45,B46,B47,B48,B49,B410,B411,B412,B413,B414;
         B51,B52,B53,B54,B55,B56,B57,B58,B59,B510,B511,B512,B513,B514;
         B61,B62,B63,B64,B65,B66,B67,B68,B69,B610,B611,B612,B613,B614;
         B71,B72,B73,B74,B75,B76,B77,B78,B79,B710,B711,B712,B713,B714;
         B81,B82,B83,B84,B85,B86,B87,B88,B89,B810,B811,B812,B813,B814;
         B91,B92,B93,B94,B95,B96,B97,B98,B99,B910,B911,B912,B913,B914;
         B101,B102,B103,B104,B105,B106,B107,B108,B109,B1010,B1011,B1012,B1013,B1014];

end

