%Função que retorna uma matriz de rotação em torno do eixo x, y ou z
function [R] = Rotacao(angulo,eixo)

if(eixo == 'x')
%Matriz de rotação em torno do eixo x
     R = [1,0,0;0,cos(angulo),-sin(angulo);0,sin(angulo),cos(angulo)];
    
end
if(eixo == 'y')
%Matriz de rotação em torno do eixo y
      R = [cos(angulo),0,sin(angulo);0,1,0;-sin(angulo),0,cos(angulo)]; 
    
end
if(eixo == 'z')
%Matriz de rotação em torno do eixo z
      R = [cos(angulo),-sin(angulo),0;sin(angulo),cos(angulo),0;0,0,1]; 
    
end
end

