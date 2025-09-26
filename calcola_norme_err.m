function [err_L2_u, err_H1_u, err_L2_p] = calcola_norme_err(griglia_conn,griglia_geom,soluzione,Ux,Uy,Press)

                                         
[xiq,etaq,pesi] = dunavant(6);  
base.xiq=xiq; base.etaq=etaq;
base.pesi=pesi; 
XY = [xiq' , etaq']';

[PHI, gradPHI, PSI]=calcola_base(base);

Nq = numel(pesi);
err_L2_u = 0;
err_L2_p = 0;
err_H1_u = 0;
aree=griglia_geom.aree;
p=griglia_conn.p;
t=griglia_conn.t;

% numero di dofs per triangolo 
N_ku=6; 
N_kp=1;

for ie = 1:griglia_conn.ne
   nodi=t(1:3,ie);
   x = p(1,nodi);
   y = p(2,nodi);
   B_K = [ x(2)-x(1) , x(3)-x(1) ; y(2)-y(1) , y(3)-y(1) ];
   B_invT = 0.5/aree(ie) * [   y(3)-y(1)  , -(y(2)-y(1)) ; -(x(3)-x(1)) ,   x(2)-x(1)   ];
   xy = B_K*XY;
   xy(1,:) = xy(1,:) + x(1);
   xy(2,:) = xy(2,:) + y(1);

   u1ex=soluzione.u1(xy(1,:),xy(2,:)); 
   u2ex=soluzione.u2(xy(1,:),xy(2,:));

   D_u1ex_x=soluzione.du1dx(xy(1,:),xy(2,:));
   D_u1ex_y=soluzione.du1dy(xy(1,:),xy(2,:));
   D_u2ex_x=soluzione.du2dx(xy(1,:),xy(2,:));
   D_u2ex_y=soluzione.du2dy(xy(1,:),xy(2,:));
   
   pex=soluzione.p(xy(1,:),xy(2,:));
   
   grad_u_esat_x=[D_u1ex_x; D_u1ex_y];
   grad_u_esat_y=[D_u2ex_x; D_u2ex_y];
   
   indici_u(1:3)=nodi; 
   indici_u(4:6)=griglia_conn.nv+griglia_conn.el2lati(ie,:);
   
   U_h_x = Ux(indici_u);
   U_h_y = Uy(indici_u);
   P_h = Press(ie);
   
  
   u_h_x = PHI'*U_h_x; % valutazione della soluzione u_h nei nodi
   u_h_y = PHI'*U_h_y; % di quadratura del triangolo di riferimento
   p_h   = PSI'*P_h;
   
   
   Unod = zeros(2*N_ku,2);
   Unod(1:2:2*N_ku-1,1) = U_h_x;
   Unod(2:2:2*N_ku,2) = U_h_x;
   grad_u_h_x = gradPHI'*Unod;
   Unod(1:2:2*N_ku-1,1) = U_h_y;
   Unod(2:2:2*N_ku,2) = U_h_y;
   grad_u_h_y = gradPHI'*Unod;
    
   err_L2_K_u = 0;
   err_L2_K_p =0;
   err_H1_K_u = 0;
   for l=1:Nq  % ciclo sui nodi di quadratura
     err_L2_K_u = err_L2_K_u + pesi(l)*((u1ex(l)-u_h_x(l))^2 + (u2ex(l)-u_h_y(l))^2 );

     err_L2_K_p = err_L2_K_p + pesi(l)*((pex(l)-p_h(l))^2); 

     vet = grad_u_esat_x(:,l) - B_invT*(grad_u_h_x(l,:))';
     err_H1_K_u = err_H1_K_u + pesi(l)*vet'*vet;
     
     vet = grad_u_esat_y(:,l) - B_invT*(grad_u_h_y(l,:))';
     err_H1_K_u = err_H1_K_u + pesi(l)*vet'*vet;
     
   end
   err_L2_K_u = err_L2_K_u*2*aree(ie);
   err_L2_K_p = err_L2_K_p*2*aree(ie);
   err_H1_K_u = err_H1_K_u*2*aree(ie);
    
   err_L2_u = err_L2_u + err_L2_K_u;
   err_L2_p = err_L2_p + err_L2_K_p;

   err_H1_u = err_H1_u + err_L2_K_u + err_H1_K_u;
 end
  
 err_L2_u = sqrt(err_L2_u);
 err_L2_p = sqrt(err_L2_p);
 err_H1_u = sqrt(err_H1_u);


return