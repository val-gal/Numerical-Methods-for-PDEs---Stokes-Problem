function [XY,O,X1D,O1D] = nodi_e_pesi(r)

 % XY: nodi di quadratura per il triangolo di riferimento.
 %     Le coordinate dei nodi sono organizzate in due colonne.
 % O: vettore colonna contenente i pesi
 %
 % X1D: nodi di quadratura per l'intervallo di riferimento [-1,1]
 % O1D: vettore colonna contenente i pesi per l'integrale 1D

 % 2D
 grado_esatto_2D = 2*r-2;
 [nodi_2D_x,nodi_2D_y,pesi_2D] = dunavant(grado_esatto_2D);  % vettori riga
 XY = [nodi_2D_x' , nodi_2D_y'];
 O = pesi_2D';
 
 % 1D
 M1D = r;  % numero di nodi
 [X1D, O1D] = zplege(M1D);
 
return
