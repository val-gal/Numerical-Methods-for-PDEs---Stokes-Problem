function griglia = struttura_griglia(p,e,t)
% Costruisce le strutture di dati relative ad una griglia non
% strutturata.
% 
% numerazione locale per ciascun elemento:
%
%   1
%   |\
%   |  \
%  3|    \ 2
%   |      \
%   |________\
%  2    1     3
% 
% (ordine antiorario)

% el2lati: da un elemento ai suoi tre lati
% el2adiacenti: da un elemento ai tre elementi adiacenti

% lati2el: per un lato fornisce i due elementi che vi si affacciano
% lati2no: passaggio da un lato ai suoi due nodi
% lnd: struttura complessa: la prima riga contiene il numero di elementi che condividono un nodo,
%      poi nella colonna vi sono i numeri degli elementi stessi.

% loc2loc: dato un lato in numerazione locale, indica qual e' l'indice locale dello stesso
%          lato rispetto all'elemento affacciato.
% lati2loc: dato un lato in numerazione assoluta, indica qual e la sua
%           posizione locale (da usare in parallelo con lati2el)


% rimuove eventuali lati interni presenti in e: sono le colonne di e per le quali entrambi gli elementi
% 6 e 7, corrispondenti ai domini che si incontrano sul lato, sono diversi da zero.
% 0 indica in e che il lato e' affacciato sul contorno
e(:,find( prod(e(6:7,:)) > 0 )) = [];

% ordina gli edges in senso antiorario
e(2:-1:1,find(e(6,:) == 0)) = e(1:2,find(e(6,:) == 0));
e(7:-1:6,find(e(6,:) == 0)) = e(6:7,find(e(6,:) == 0));

ne = size(t,2);
nv = size(p,2);
nb = size(e,2);
nl = 0.5*(3*ne+nb);  % numero totale di lati (quelli interni sono in comune tra due elementi)
ni = nl-nb;

griglia = struct('p',p, ...
                 'e',e, ...
		 't',t, ...
		 'ne',ne, ...
		 'nv',nv, ...
		 'nb',nb, ...
		 'nl',nl, ...
		 'ni',ni, ...
		 'el2lati', zeros(ne,3), ...
		 'el2adiacenti', zeros(ne,3), ...
		 'lati2no', zeros(nl,2), ...
		 'lati2el', zeros(nl,2), ...
		 'lnd', [], ...
		 'loc2loc',zeros(ne,3), ...
		 'lati2loc', zeros(nl,2));
		 
% viene ora costruita una matrice di incidenze che contiene per ogni
% coppia di nodi un numero diverso da zero se quella coppia rappresenta
% un lato della griglia.
% Il numero indica l'elemento cui il lato appartiene (grazie al fatto
% che la t e' ordinata in senso antiorario un lato e' visto dai due
% elementi che lo condividono come i,j e j,i). Se un lato e' di contorno
% compare il valore convenzionale 0.5 .

progr = [1:ne];
L = sparse(t(1,:),t(2,:),progr,nv,nv)+ ...
    sparse(t(2,:),t(3,:),progr,nv,nv)+ ...
    sparse(t(3,:),t(1,:),progr,nv,nv);
    
% conviene assemblare ora lnd
prima_riga = sum(L~=0,1)+1;
griglia.lnd = zeros(max(prima_riga) , nv);
griglia.lnd(1,:) = prima_riga;
for in=1:nv  % ciclo sui nodi
   griglia.lnd(2:prima_riga(in),in) = nonzeros(L(:,in));
end

L = L + sparse(e(2,:),e(1,:),0.5*ones(1,nb),nv,nv);
Lloc = sparse(t(1,:),t(2,:),3*ones(1,ne),nv,nv)+ ...
       sparse(t(2,:),t(3,:),ones(1,ne),nv,nv)+ ...
       sparse(t(3,:),t(1,:),2*ones(1,ne),nv,nv)+ ...
       sparse(e(2,:),e(1,:),[1:nb],nv,nv);


% ciclo di definizione dei lati e costruzione delle strutture dati
lato = 0;  % lati interni (quelli di bordo sono messi per ultimi)
for ie=1:ne  % ciclo sugli elementi
   for il=1:3  % ciclo sui tre lati di ogni elemento
      
      nodo1 = t(1+mod(il,3),ie);
      nodo2 = t(1+mod(il+1,3),ie);
      ie2 = L(nodo2,nodo1);  % secondo elemento
      
      if ie2>ie  % il lato deve essere creato
        
	lato = lato+1;
	il2 = Lloc(nodo2,nodo1);  % posizione locale per il secondo elemento
	griglia.el2lati(ie,il) = lato;
	griglia.el2lati(ie2,il2) = lato;
	griglia.el2adiacenti(ie,il) = ie2;
	griglia.el2adiacenti(ie2,il2) = ie;
	griglia.lati2no(lato,:) = [nodo1 , nodo2];
	griglia.lati2el(lato,:) = [ie , ie2];  % il primo elemento e' a sinistra andando 
	%                                        nella direzione nodo1->nodo2
	griglia.loc2loc(ie,il) = il2;
	griglia.loc2loc(ie2,il2) = il;
	griglia.lati2loc(lato,:) = [il il2];
	L(nodo1,nodo2) = -lato;
	
      elseif ie2==0.5   % il lato e' di bordo, e deve essere creato.
                       % I lati di bordo sono numerati coerentemente
		       % con l'ordine che hanno in e
	latob = ni+Lloc(nodo2,nodo1);
	griglia.el2lati(ie,il) = latob;
	griglia.el2adiacenti(ie,il) = -e(5,latob-ni);  % indice del tratto di bordo
	griglia.lati2no(latob,:) = [nodo1 , nodo2];
	griglia.lati2el(latob,:) = [ie , -e(5,latob-ni)];  % l'indice dell'unico elemento e' sempre
	%                                                 il primo
	griglia.lati2loc(latob,1) = il;  % il secondo e' lasciato a 0
	
	% tutte le altre strutture sono lasciate a zero
	
      end % se ie2<ie il lato e' interno ed e' gia' stato creato.
   
   end
   
end

return
