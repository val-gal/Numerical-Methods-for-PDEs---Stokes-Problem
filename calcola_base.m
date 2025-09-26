function [PHI, gradPHI, PSI]=calcola_base(base)

phi1=@(x,y) (1-x-y).*(1-2.*x-2.*y);
phi2=@(x,y) x.*(2.*x-1);
phi3=@(x,y) y.*(2.*y-1);
phi6=@(x,y) 4.*x.*(1-x-y);
phi4=@(x,y) 4.*x.*y;
phi5=@(x,y) 4.*y.*(1-x-y);

phi1_x=@(x,y) -3+4.*x+4.*y; phi1_y=@(x,y) -3+4.*x+4.*y; 
phi2_x=@(x,y) -1+4.*x+0.*y; phi2_y=@(x,y) 0+0.*x+0.*y; 
phi3_x=@(x,y) 0+0.*x+0.*y; phi3_y=@(x,y) -1+0.*x+4.*y; 
phi6_x=@(x,y) 4-8.*x-4.*y; phi6_y=@(x,y) 0-4.*x+0.*y;
phi4_x=@(x,y) 0+0.*x+4.*y; phi4_y=@(x,y) 0+4.*x+0.*y;
phi5_x=@(x,y) 0+0.*x-4.*y; phi5_y=@(x,y) 4-4.*x-8.*y;

xiq=base.xiq; etaq=base.etaq;
PHI(1,:)=phi1(xiq,etaq);
PHI(2,:)=phi2(xiq,etaq);
PHI(3,:)=phi3(xiq,etaq);
PHI(4,:)=phi4(xiq,etaq);
PHI(5,:)=phi5(xiq,etaq);
PHI(6,:)=phi6(xiq,etaq);

psi=@(x,y) 1+0.*x+0.*y;
PSI(1,:)=psi(xiq,etaq);

gradPHI(1,:)=phi1_x(xiq,etaq); gradPHI(2,:)=phi1_y(xiq,etaq);
gradPHI(3,:)=phi2_x(xiq,etaq); gradPHI(4,:)=phi2_y(xiq,etaq);
gradPHI(5,:)=phi3_x(xiq,etaq); gradPHI(6,:)=phi3_y(xiq,etaq);
gradPHI(7,:)=phi4_x(xiq,etaq); gradPHI(8,:)=phi4_y(xiq,etaq);
gradPHI(9,:)=phi5_x(xiq,etaq); gradPHI(10,:)=phi5_y(xiq,etaq);
gradPHI(11,:)=phi6_x(xiq,etaq); gradPHI(12,:)=phi6_y(xiq,etaq);

return