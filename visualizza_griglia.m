function visualizza_griglia(griglia)
% visualizza_griglia(griglia)
% Funzione per la visualizzazione della struttura di una
% griglia di calcolo. Il parametro griglia e' la struttura
% restituita da struttura_griglia

p = griglia.p;
e = griglia.e;
t = griglia.t;
lati2no = griglia.lati2no;

figure
% disegno i triangoli e li numero
for i=1:size(t,2)
    hold on;
    ogg = plot([p(1,t(1,i)) p(1,t(2,i)) p(1,t(3,i)) p(1,t(1,i))],[p(2,t(1,i)) p(2,t(2,i)) p(2,t(3,i)) p(2,t(1,i))]);
    set(ogg,'color','black');
    ogg = text(1/3*(p(1,t(1,i))+p(1,t(2,i))+p(1,t(3,i))),1/3*(p(2,t(1,i))+p(2,t(2,i))+p(2,t(3,i))),num2str(i));
    set(ogg,'color','magenta','FontSize',14);
end
% numero i nodi
for i=1:size(p,2)
    hold on;
    text(p(1,i),p(2,i),num2str(i))
end
% scrivo il marker per i lati sul contorno
for i=1:size(e,2)
    hold on;
    ogg = text(0.53*(p(1,e(1,i))+p(1,e(2,i))),0.53*(p(2,e(1,i))+p(2,e(2,i))),num2str(e(5,i)),'color','red');
    set(ogg,'FontSize',14);
end

% numero i lati
for i=1:griglia.nl
    hold on
    text(0.5*(p(1,lati2no(i,1))+p(1,lati2no(i,2))), ...
         0.5*(p(2,lati2no(i,1))+p(2,lati2no(i,2))),num2str(i),'color','green');
end
    
axis equal;

return
