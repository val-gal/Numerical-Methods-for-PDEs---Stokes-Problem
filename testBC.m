function [UDirx, UDiry]=testBC(nome_bordo,x,y)

UDirx=[]; UDiry=[];
switch(nome_bordo)
    case(1)
        UDirx=0; UDiry=0;
    case{2,3,4}
        UDirx=0; UDiry=0;
end


return