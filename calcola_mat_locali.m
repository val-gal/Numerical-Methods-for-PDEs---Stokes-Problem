function [Ak,B1k,B2k,Dk, f1k, f2k]=calcola_mat_locali(griglia_conn, griglia_geom, dati, base, ie)

vertici=griglia_conn.t(1:3,ie); % nome dei vertici dell'elemento ie
xv=griglia_conn.p(1,vertici);
yv=griglia_conn.p(2,vertici);

x1=xv(1); x2=xv(2); x3=xv(3);
y1=yv(1); y2=yv(2); y3=yv(3);

area=griglia_geom.aree(ie);
B=[x2-x1, x3-x1; y2-y1, y3-y1]; % mappa affine
BinvT=1/(2*area)* [y3-y1, y1-y2; x1-x3, x2-x1]; % inversa trasposta

pesi=base.pesi; % pesi di quadratura
nodiq=[base.xiq; base.etaq]; % nodi di quadratura

Nq=numel(pesi);
% mappo i nodi di quadratura nel dominio fisico
xy_nodi=B*nodiq+[x1*ones(1,Nq); y1*ones(1,Nq)]; % dim=2*Nq, con lo shift 

% valuto i coefficienti nei nodi di quadratura fisici
f1=dati.f1(xy_nodi(1,:), xy_nodi(2,:));
f2=dati.f2(xy_nodi(1,:), xy_nodi(2,:));

Ak=zeros(6);
B1k=zeros(1,6);
B2k=zeros(1,6);
Dk=zeros(1,1);
f1k=zeros(6,1); % termini noti
f2k=zeros(6,1);

gradPHI=base.gradPHI; % dim= 12*Nq

for r=1:Nq % ciclo sui nodi di quadratura
   for i=1:6 % ciclo sulle test vh
       for j=1:6 % ciclo sulle shape vh
           Ak(i,j)=Ak(i,j)+pesi(r)*((BinvT*gradPHI(2*i-1:2*i,r))'*(BinvT*gradPHI(2*j-1:2*j,r)));
       end % shape vh
       f1k(i)=f1k(i)+pesi(r)*f1(r)*base.PHI(i,r);
       f2k(i)=f2k(i)+pesi(r)*f2(r)*base.PHI(i,r);
   end % test vh
end % nodi

for r=1:Nq % ciclo sui nodi di quadratura
    for ii=1:6
        gradPHI_xy(2*ii-1:2*ii)=BinvT*gradPHI(2*ii-1:2*ii,r);
    end
    for j=1:6 % funzioni shape vh
            B1k(j)=B1k(j)+pesi(r)*(gradPHI_xy(2*j-1)*base.PSI(r));
            B2k(j)=B2k(j)+pesi(r)*(gradPHI_xy(2*j)*base.PSI(r));
    end % shape vh
end % nodi 

% costruzione matrice vincolo pressione media nulla
for r=1:Nq % ciclo sui nodi di quadratura
     Dk(1,1)=Dk(1,1)+pesi(r)+base.PSI(1,r);
end

Ak=Ak*2*area;
B1k=B1k*2*area;
B2k=B2k*2*area;
Dk=Dk*2*area;
f1k=f1k*2*area;
f2k=f2k*2*area;


return