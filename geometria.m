function griglia_geom = geometria(griglia)

ne = griglia.ne;
nl = griglia.nl;
el2lati = griglia.el2lati;
p = griglia.p;
t = griglia.t;
lati2no = griglia.lati2no;

griglia_geom = struct( ...
                       'xm',zeros(nl,1), ... % punti medi dei lati
                       'ym',zeros(nl,1), ...
                       'xb',zeros(ne,1), ... % baricentri degli elementi
                       'yb',zeros(ne,1), ...
		       'lunghLati',zeros(nl,1), ... % lunghezze lati
                       'aree',zeros(ne,1), ... % aree elementi
                       'nx',zeros(nl,1), ...  % normali assolute, riferite ai lati
                       'ny',zeros(nl,1), ...
                       'el2normali',zeros(2,3,ne), ... % normali uscenti, riferite agli elementi
                       'el2tangenti',zeros(2,3,ne) );  % normali e tangenti sono come vettori colonna

% ciclo sui lati
for ll=1:nl
    nodi = lati2no(ll,:);
    
    griglia_geom.xm(ll) = sum(p(1,nodi))/2;
    griglia_geom.ym(ll) = sum(p(2,nodi))/2;
    
    griglia_geom.lunghLati(ll) = sqrt( (p(1,nodi(1))-p(1,nodi(2)))^2 + (p(2,nodi(1))-p(2,nodi(2)))^2 );

    griglia_geom.nx(ll)=(p(2,nodi(2))-p(2,nodi(1)))/griglia_geom.lunghLati(ll);
    griglia_geom.ny(ll)=-(p(1,nodi(2))-p(1,nodi(1)))/griglia_geom.lunghLati(ll); 
end    


% ciclo sugli elementi
for ie=1:ne

    x=p(1,t(:,ie));
    y=p(2,t(:,ie));
  
    % Vertici del triangolo
    x1 = x(1); x2 = x(2); x3 = x(3);
    y1 = y(1); y2 = y(2); y3 = y(3);

    % Calcolo del baricentro del triangolo
    griglia_geom.xb(ie)=(x1+x2+x3)/3;
    griglia_geom.yb(ie)=(y1+y2+y3)/3;

    % Calcolo dell'area dell'elemento
    %
    %      1   | x1  x2  x3 |
    % T = ---  | y1  y2  y3 |          
    %      2   | 1   1   1  |
    %
    griglia_geom.aree(ie) = 0.5*(x1*(y2-y3)+x2*(y3-y1)+x3*(y1-y2));   % sviluppo secondo la prima riga

    % calcolo delle normali uscenti


    for n1=1:3  % ciclo sui tre nodi
       n2 = rem(n1,3)+1;
       n3 = rem(n1+1,3)+1;
       nodo2 = t(n2,ie);
       nodo3 = t(n3,ie);
       lato23 = el2lati(ie,n1);       

       nxlato23 =  (p(2,nodo3)-p(2,nodo2))/griglia_geom.lunghLati(lato23);
       nylato23 = -(p(1,nodo3)-p(1,nodo2))/griglia_geom.lunghLati(lato23);

       griglia_geom.el2normali(1,n1,ie) = nxlato23;
       griglia_geom.el2normali(2,n1,ie) = nylato23;

       griglia_geom.el2tangenti(1,n1,ie) = -nylato23;
       griglia_geom.el2tangenti(2,n1,ie) = nxlato23; 
    end
  
end

return
