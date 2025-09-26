function [griglia_conn, griglia_geom, base, bordo, dati, sol_esatta]=prepara_dati(caso_test)

[griglia, dati, bordo, sol_esatta]=feval(caso_test);
griglia_conn=struttura_griglia(griglia.p, griglia.e, griglia.t);
griglia_geom=geometria(griglia_conn);

degree=2;
[xiq,etaq,pesi]=dunavant(degree);
base.xiq=xiq;
base.etaq=etaq;
base.pesi=pesi;

[PHI,gradPHI,PSI]=calcola_base(base);
base.PHI=PHI;
base.gradPHI=gradPHI;
base.PSI=PSI;

%griglia_conn.nodip=[griglia_geom.xb'; griglia_geom.yb'];
griglia_conn.nodiu=[griglia_conn.p,[griglia_geom.xm'; griglia_geom.ym']];

%griglia_conn.el2nodip=griglia_conn.t(1:3,:)';
griglia_conn.el2nodiu(:,1:3)=griglia_conn.t(1:3,:)';
griglia_conn.el2nodiu(:,4:6)=griglia_conn.nv+griglia_conn.el2lati;

% condizioni al bordo
bc_marker=bordo.tipo_bc(2,griglia_conn.e(5,:));
lati_Dirichlet=find(bc_marker==-1)+griglia_conn.ni;
lati_Neumann=find(bc_marker==-2)+griglia_conn.ni;

nodi_Dirichlet=griglia_conn.lati2no(lati_Dirichlet,:);
nodi_Dirichlet=unique(nodi_Dirichlet);
medi_Dirichlet=lati_Dirichlet';

bordo.medi_Dirichlet=medi_Dirichlet;
bordo.bc_marker=bc_marker;
bordo.lati_Dirichlet=lati_Dirichlet;
bordo.nodi_Dirichlet=nodi_Dirichlet;
bordo.lati_Neumann=lati_Neumann;


return