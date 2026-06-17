function [R] = VetorToMatrix(r)
if(length(r) ==9)
R  = [r(1),r(2),r(3);r(4),r(5),r(6);r(7),r(8),r(9)];
else

    
   R = [r(1),0,r(2);0,1,0;-r(2),0,r(1)];
    
end
end

