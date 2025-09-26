function [nodi, pesi]= calcola_quadratura(degree)

% calcola dalle formule di Dunavant nodi e pesi di quadratura per
% l'integrazione su un triangolo di riferimento con grado di esattezza =
% degree

[xq, yq, pesi]=dunavant(degree); 
% dunavant assegna le coordinate del triangolo di riferimento se dò solo degree
% altrimenti caso 0: coordinate del baricentro
% caso 1: generano  nodi interni ecc
% nodi ha dimensione 2 x Nq
nodi(1,:)=xq;
nodi(2,:)=yq;

return