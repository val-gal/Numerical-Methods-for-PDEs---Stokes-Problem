clearvars, close all

% Metodo P1-P0
% nu=1

addpath ./mesh
caso_test='test';
[griglia_conn, griglia_geom, base, bordo, dati, sol_esatta]=prepara_dati(caso_test);

dim_u=griglia_conn.nv; 
dim_p=griglia_conn.ne;
dim=2*dim_u+dim_p+1;   %dimensione matrice

A=zeros(dim);
RHS=zeros(dim,1);

N_u=3; N_p=1;  %dofs per ciascuna componente

for ie=1:griglia_conn.ne
    % 1. costruisco le matrici locali
    [Ak,B1k,B2k,Dk,f1k,f2k]=calcola_mat_locali(griglia_conn, griglia_geom, dati, base, ie);
    B1kT=B1k'; B2kT=B2k'; DkT=Dk'; 
    
    % 2. assemblo in matrice globale
     nodi_iu=griglia_conn.el2nodiu(ie,:);
     A(nodi_iu,nodi_iu)=A(nodi_iu,nodi_iu)+Ak;
     A(dim_u+nodi_iu,dim_u+nodi_iu)=A(dim_u+nodi_iu,dim_u+nodi_iu)+Ak;
       
     nodi_ip=ie;
     A(nodi_iu,2*dim_u+nodi_ip)=A(nodi_iu,2*dim_u+nodi_ip)-B1kT;
     A(dim_u+nodi_iu,2*dim_u+nodi_ip)=A(dim_u+nodi_iu,2*dim_u+nodi_ip)-B2kT;
       
     RHS(nodi_iu)=RHS(nodi_iu)+f1k;
     RHS(dim_u+nodi_iu)=RHS(dim_u+nodi_iu)+f2k;
       
     A(2*dim_u+nodi_ip,nodi_iu)=A(2*dim_u+nodi_ip,nodi_iu)-B1k;
     A(2*dim_u+nodi_ip,dim_u+nodi_iu)=A(2*dim_u+nodi_ip,dim_u+nodi_iu)-B2k;
       
     A(2*dim_u+nodi_ip,end)=A(2*dim_u+nodi_ip,end)+DkT;
     A(end,2*dim_u+nodi_ip)=A(end,2*dim_u+nodi_ip)+Dk;
       
end

% impongo le BCs
nDir=numel(bordo.nodi_Dirichlet); % numero dei nodi di bordo Dirichlet
fileBC=strcat(caso_test,'BC');
for i=1:numel(bordo.nodi_Dirichlet)
   nome_lato=find(griglia_conn.lati2no(:)== bordo.nodi_Dirichlet(i)); % tutti i lati che vedono il nodo i
   nome_lato=intersect(nome_lato,bordo.lati_Dirichlet); % da quelli sopra estraggo solo quelli sul bordo
   nome_bordo=griglia_conn.e(5,nome_lato(1)-griglia_conn.ni);
   [UDirx,UDiry]=feval(fileBC,nome_bordo,griglia_conn.p(1,bordo.nodi_Dirichlet(i)),griglia_conn.p(2,bordo.nodi_Dirichlet(i)));
   UDir(i)=UDirx; 
   UDir(nDir+i)=UDiry;
end

% trucco di Irons
for i=1:griglia_conn.nv
    nome_nodo=find(bordo.nodi_Dirichlet==i);
    if(~isempty(nome_nodo)) % è sul bordo
        A(i,:)=0; A(i,i)=1;
        A(dim_u+i,:)=0; A(dim_u+i,dim_u+i)=1;
        RHS(i)=UDir(nome_nodo);
        RHS(dim_u+i)=UDir(nDir+nome_nodo);
    end
end

%risolvo il sistema lineare
A=sparse(A);    %dato che A è singolare proviamo a "sparseggiarla"
Sol=A\RHS;

% plot
U1=Sol(1:griglia_conn.nv);
U2=Sol(dim_u+1:dim_u+griglia_conn.nv);
Press=Sol(2*dim_u+1:end-1);
lambda=Sol(end);

figure(1), pdesurf(griglia_conn.p, griglia_conn.t,Press')
title('Campo di pressione')

figure(2), pdeplot(griglia_conn.p, griglia_conn.t, 'flowdata', [U1,U2])
title('Campo vettoriale di spostamento')
