function[A] = Matriz_A(R)
%u = [f2,f3,f4,f5,t2,t3,t4,t5]
%parametros da aeronave
[d_BC1,dAB,dCA,m,beta,I] = parametros();

%matrizes de rotacao

R_IB = R{1};
R_C2 = R{2};
R_C3 = R{3};
R_C4 = R{4};
R_C5 = R{5};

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
%matrizes Aue multiplicam as aceleracoes(VIB,WIB,ALPHAS) da eAuacao de
%translacao(corpo principal)
M_VIB_T = m;
M_WIB_T = R_IB*(-m1*S(d_BC1)-m2*S(p_BC2)-m3*S(p_BC3)-m4*S(p_BC4)-m5*S(p_BC5));

M_alpha2_T = -m2*R_IB*R_C2*S(d_A2C2)*a_i(2,beta);
M_alpha3_T = -m3*R_IB*R_C3*S(d_A3C3)*a_i(3,beta);
M_alpha4_T = -m4*R_IB*R_C4*S(d_A4C4)*a_i(4,beta);
M_alpha5_T = -m5*R_IB*R_C5*S(d_A5C5)*a_i(5,beta);


%matrizes que multiplicam as aceleracoes(VIB,WIB,ALPHAS) da eAuacao de
%rotacao(corpo princial)
M_VIB_R =  (m1*S(d_BC1)+m2*S(p_BC2)+m3*S(p_BC3)+m4*S(p_BC4)+m5*S(p_BC5))*R_IB';
M_WIB_R =  (-m1*S(d_BC1)*S(d_BC1)-m2*S(p_BC2)*S(p_BC2)-m3*S(p_BC3)*S(p_BC3)-m4*S(p_BC4)*S(p_BC4)-m5*S(p_BC5)*S(p_BC5)+I1+R_C2*I2*R_C2'+R_C3*I3*R_C3'+R_C4*I4*R_C4'+R_C5*I5*R_C5');

M_alpha2_R = (-m2*S(p_BC2)*R_C2*S(d_A2C2)+R_C2*I2)*a_i(2,beta);
M_alpha3_R = (-m3*S(p_BC3)*R_C3*S(d_A3C3)+R_C3*I3)*a_i(3,beta);
M_alpha4_R = (-m4*S(p_BC4)*R_C4*S(d_A4C4)+R_C4*I4)*a_i(4,beta);
M_alpha5_R = (-m5*S(p_BC5)*R_C5*S(d_A5C5)+R_C5*I5)*a_i(5,beta);

%matrizes que multiplicam as aceleracoes(VIB,WIB,ALPHAS) da eAuacao de
%rotacao(propulsor 2)
M_alpha2_P2 = a_i(2,beta)'*(I2-m2*S(d_A2C2)*S(d_A2C2))*a_i(2,beta);

M_VIB_P2 = a_i(2,beta)'*m2*S(d_A2C2)*R_C2'*R_IB';
M_WIB_P2 = a_i(2,beta)'*(I2*R_C2'-m2*S(d_A2C2)*R_C2'*S(p_BC2));


%matrizes que multiplicam as aceleracoes(VIB,WIB,ALPHAS) da eAuacao de
%rotacao(propulsor 3)
M_alpha3_P3 = a_i(3,beta)'*(I3-m3*S(d_A3C3)*S(d_A3C3))*a_i(3,beta);

M_VIB_P3 = a_i(3,beta)'*m3*S(d_A3C3)*R_C3'*R_IB';
M_WIB_P3 = a_i(3,beta)'*(I3*R_C3'-m3*S(d_A3C3)*R_C3'*S(p_BC3));


%matrizes que multiplicam as aceleracoes(VIB,WIB,ALPHAS) da eAuacao de
%rotacao(propulsor 4)
M_alpha4_P4 = a_i(4,beta)'*(I4-m4*S(d_A4C4)*S(d_A4C4))*a_i(4,beta);

M_VIB_P4 = a_i(4,beta)'*m4*S(d_A4C4)*R_C4'*R_IB';
M_WIB_P4 = a_i(4,beta)'*(I4*R_C4'-m4*S(d_A4C4)*R_C4'*S(p_BC4));



%matrizes Aue multiplicam as aceleracoes(VIB,WIB,ALPHAS) da eAuacao de
%rotacao(propulsor 5)

M_alpha5_P5 = a_i(5,beta)'*(I5-m5*S(d_A5C5)*S(d_A5C5))*a_i(5,beta);
M_VIB_P5 = a_i(5,beta)'*m5*S(d_A5C5)*R_C5'*R_IB';
M_WIB_P5 = a_i(5,beta)'*(I5*R_C5'-m5*S(d_A5C5)*R_C5'*S(p_BC5));

%-------------Funcao A*d_x = f(x)+B*u-------------------
%matriz A 10X10

%translacao do corpo principal
A11 = M_VIB_T(1,1);
A12 = M_VIB_T(1,2);
A13 = M_VIB_T(1,3);
A14 = M_WIB_T(1,1);
A15 = M_WIB_T(1,2);
A16 = M_WIB_T(1,3);
A17 = M_alpha2_T(1);
A18 = M_alpha3_T(1);
A19 = M_alpha4_T(1);
A110 = M_alpha5_T(1);

A21 = M_VIB_T(2,1);
A22 = M_VIB_T(2,2);
A23 = M_VIB_T(2,3);
A24 = M_WIB_T(2,1);
A25 = M_WIB_T(2,2);
A26 = M_WIB_T(2,3);
A27 = M_alpha2_T(2);
A28 = M_alpha3_T(2);
A29 = M_alpha4_T(2);
A210 = M_alpha5_T(2);

A31 = M_VIB_T(3,1);
A32 = M_VIB_T(3,2);
A33 = M_VIB_T(3,3);
A34 = M_WIB_T(3,1);
A35 = M_WIB_T(3,2);
A36 = M_WIB_T(3,3);
A37 = M_alpha2_T(3);
A38 = M_alpha3_T(3);
A39 = M_alpha4_T(3);
A310 = M_alpha5_T(3);
%trotacao do corpo principal
A41 = M_VIB_R(1,1);
A42 = M_VIB_R(1,2);
A43 = M_VIB_R(1,3);
A44 = M_WIB_R(1,1);
A45 = M_WIB_R(1,2);
A46 = M_WIB_R(1,3);
A47 = M_alpha2_R(1);
A48 = M_alpha3_R(1);
A49 = M_alpha4_R(1);
A410 = M_alpha5_R(1);

A51 = M_VIB_R(2,1);
A52 = M_VIB_R(2,2);
A53 = M_VIB_R(2,3);
A54 = M_WIB_R(2,1);
A55 = M_WIB_R(2,2);
A56 = M_WIB_R(2,3);
A57 = M_alpha2_R(2);
A58 = M_alpha3_R(2);
A59 = M_alpha4_R(2);
A510 = M_alpha5_R(2);

A61 = M_VIB_R(3,1);
A62 = M_VIB_R(3,2);
A63 = M_VIB_R(3,3);
A64 = M_WIB_R(3,1);
A65 = M_WIB_R(3,2);
A66 = M_WIB_R(3,3);
A67 = M_alpha2_R(3);
A68 = M_alpha3_R(3);
A69 = M_alpha4_R(3);
A610 = M_alpha5_R(3);

%propulsor 2

A71 = M_VIB_P2(1);
A72 = M_VIB_P2(2);
A73 = M_VIB_P2(3);
A74 = M_WIB_P2(1);
A75 = M_WIB_P2(2);
A76 = M_WIB_P2(3);
A77 =  M_alpha2_P2;
A78 =  0;
A79 =  0;
A710 = 0;

%propulsor 3

A81 = M_VIB_P3(1);
A82 = M_VIB_P3(2);
A83 = M_VIB_P3(3);
A84 = M_WIB_P3(1);
A85 = M_WIB_P3(2);
A86 = M_WIB_P3(3);
A87 =  0;
A88 =  M_alpha3_P3;
A89 =  0;
A810 = 0;

%propulsor 4

A91 = M_VIB_P4(1);
A92 = M_VIB_P4(2);
A93 = M_VIB_P4(3);
A94 = M_WIB_P4(1);
A95 = M_WIB_P4(2);
A96 = M_WIB_P4(3);
A97 =  0;
A98 =  0;
A99 =  M_alpha4_P4;
A910 = 0;

%propulsor 5

A101 = M_VIB_P5(1);
A102 = M_VIB_P5(2);
A103 = M_VIB_P5(3);
A104 = M_WIB_P5(1);
A105 = M_WIB_P5(2);
A106 = M_WIB_P5(3);
A107 =  0;
A108 =  0;
A109 =  0;
A1010 = M_alpha5_P5;
%matriz A
A = [A11,A12,A13,A14,A15,A16,A17,A18,A19,A110;
     A21,A22,A23,A24,A25,A26,A27,A28,A29,A210;
     A31,A32,A33,A34,A35,A36,A37,A38,A39,A310;
     A41,A42,A43,A44,A45,A46,A47,A48,A49,A410;
     A51,A52,A53,A54,A55,A56,A57,A58,A59,A510;
     A61,A62,A63,A64,A65,A66,A67,A68,A69,A610;
     A71,A72,A73,A74,A75,A76,A77,A78,A79,A710;
     A81,A82,A83,A84,A85,A86,A87,A88,A89,A810;
     A91,A92,A93,A94,A95,A96,A97,A98,A99,A910;
     A101,A102,A103,A104,A105,A106,A107,A108,A109,A1010];

end

