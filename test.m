function [griglia,dati,bordo,sol_esatta]=test()

load('quadrato16.mat')
griglia.p=p;
griglia.e=e;
griglia.t=t;

f1=@(x,y) 4.*pi.^2.*(sin(2.*x.*pi) + sin(2.*y.*pi) - 2.*cos(2.*x.*pi).*sin(2.*y.*pi));
f2=@(x,y) -4.*pi.^2.*(sin(2.*x.*pi) + sin(2.*y.*pi) - 2.*cos(2.*y.*pi).*sin(2.*x.*pi));
dati.f1=f1;
dati.f2=f2;

tipo_bc=[1 2 3 4
        -1 -1 -1 -1];
    
bordo.tipo_bc=tipo_bc;

u1=@(x,y) sin(2*pi*y)-cos(2*pi*x).*sin(2*pi*y);
u2=@(x,y) cos(2*pi*y).*sin(2*pi*x)-sin(2*pi*x);
p=@(x,y) -2*pi*(cos(2*pi*x)-cos(2*pi*y));
du1dx=@(x,y) 2.*pi.*sin(2.*x.*pi).*sin(2.*y.*pi);
du1dy=@(x,y) 2.*pi.*cos(2.*y.*pi) - 2.*pi.*cos(2.*x.*pi).*cos(2.*y.*pi);
du2dx=@(x,y) 2.*pi.*cos(2.*x.*pi).*cos(2.*y.*pi) - 2.*pi.*cos(2.*x.*pi);
du2dy=@(x,y) -2.*pi.*sin(2.*x.*pi).*sin(2.*y.*pi);

sol_esatta.u1=u1;
sol_esatta.u2=u2;
sol_esatta.du1dx=du1dx;
sol_esatta.du1dy=du1dy;
sol_esatta.du2dx=du2dx;
sol_esatta.du2dy=du2dy;
sol_esatta.p=p;

return