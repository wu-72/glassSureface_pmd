function [crossPoint,crossPointNormal,nanIndex]=GetTraceCrossPoint2Object_ChebyshevSurface(startPoint,incidentDirection,chebCoef,Delta_z,normalFactor,initialH)

%方向一定要指向被测物体

diffFactor=1e-9;
maxIter=150;
tValue=initialH;
deleteIndexTrace=1:size(startPoint,1);
generalIndex=1:size(startPoint,1);

for iter=1:maxIter
    %差分前
    crossPointTrace=startPoint+tValue.*incidentDirection;
%     [az,idx]=ZernikeSurface(crossPointTrace(:,1),crossPointTrace(:,2),chebCoef,normalFactor);
    order = 6;
    [az, idx] = ChebyshevSurface_idx(crossPointTrace(:,1),crossPointTrace(:,2), chebCoef, normalFactor, order);
    removeIndex=find(idx==0); 
    crossPointSurfZ=zeros(size(idx));
    crossPointSurfZ(idx==1)=az+Delta_z;
    
    %差分后
    tValue_d=tValue+diffFactor;
    crossPointTrace_d=startPoint+tValue_d.*incidentDirection;
%     [az_d,idx_d]=ZernikeSurface(crossPointTrace_d(:,1),crossPointTrace_d(:,2),chebCoef,normalFactor);
     order = 6;
    [az_d, idx_d] = ChebyshevSurface_idx(crossPointTrace_d(:,1),crossPointTrace_d(:,2), chebCoef, normalFactor, order);
    removeIndex_d=find(idx_d==0);
    crossPointSurfZ_d=zeros(size(idx_d));
    crossPointSurfZ_d(idx_d==1)=az_d+Delta_z;

    crossPointTrace(union(removeIndex,removeIndex_d),:)=[];
    crossPointSurfZ(union(removeIndex,removeIndex_d),:)=[];
    crossPointTrace_d(union(removeIndex,removeIndex_d),:)=[];
    crossPointSurfZ_d(union(removeIndex,removeIndex_d),:)=[];
    tValue(union(removeIndex,removeIndex_d),:)=[];
    startPoint(union(removeIndex,removeIndex_d),:)=[];
    incidentDirection(union(removeIndex,removeIndex_d),:)=[];
    deleteIndexTrace(union(removeIndex,removeIndex_d))=[];
    
    erro=abs(crossPointTrace(:,3)-crossPointSurfZ);
    erro_d=abs(crossPointTrace_d(:,3)-crossPointSurfZ_d);
    
    %计算雅克比矩阵(n*m，m为未知数个数)
    residual=(erro_d-erro);
    J=residual/diffFactor;
    deltStepNext=-erro./J;
    tValue=tValue+deltStepNext;
    
    if(max(abs(erro))<100*diffFactor)
        crossPoint=crossPointTrace;
        break;
    end
    
    if iter==maxIter
        crossPoint=crossPointTrace;
        disp(num2str(max(abs(erro))));
        disp('还有一些点没有收敛，建议增加迭代次数！*');
        break;
    end
    
end
crossPointNormal=GetNomalByChebyshev(crossPoint,chebCoef,normalFactor);

valueIndex=intersect(generalIndex,deleteIndexTrace);
nanIndex=setdiff(generalIndex,valueIndex);

if isempty(valueIndex)
    crossPointNormal=[nan,nan,nan];
    crossPoint=[nan,nan,nan];
end

end






% function [crossPoint,crossPointNormal]=GetTraceCrossPoint2Object_ZernikSurface(startPoint,incidentDirection,zernikCoef,Delta_z,radius,normalFactor,initialH)
% 
% sumNum=size(startPoint,1);
% crossPoint=zeros(sumNum,3);
% diffFactor=1e-9;
% maxIter=30;
% 
% for index=1:sumNum
%     tValue=initialH(index);
%     for iter=1:maxIter
%         %差分前
%         crossPointTrace=startPoint(index,:)+tValue.*incidentDirection(index,:);
%         crossPointSurfZ=ZernikeSurface(crossPointTrace(:,1),crossPointTrace(:,2),zernikCoef,radius)+Delta_z;
%         if isempty(crossPointSurfZ)
%             crossPoint(index,:)=[nan,nan,nan];
%             break;
%         end
%         erro=abs(crossPointTrace(:,3)-crossPointSurfZ);
%         %差分后
%         tValue_d=tValue+diffFactor;
%         crossPointTrace_d=startPoint(index,:)+tValue_d.*incidentDirection(index,:);
%         crossPointSurfZ_d=ZernikeSurface(crossPointTrace_d(:,1),crossPointTrace_d(:,2),zernikCoef,radius)+Delta_z;
%         if isempty(crossPointSurfZ_d)
%             crossPoint(index,:)=[nan,nan,nan];
%             break;
%         end
%         erro_d=abs(crossPointTrace_d(:,3)-crossPointSurfZ_d);
%         
%         %计算雅克比矩阵(n*m，m为未知数个数)
%         residual=(erro_d-erro);
%         J=residual/diffFactor;
%         deltStepNext=-erro./J;
%         tValue=tValue+deltStepNext;
%         
%         if(max(abs(erro))<1000*diffFactor)
%             crossPoint(index,:)=crossPointTrace;
%             break;
%         end
%         
%         if iter==maxIter
%             crossPoint(index,:)=[nan,nan,nan];
%             break;
%         end
%         
%     end
% end
%     crossPointNormal=GetNomalByZernik(crossPoint,zernikCoef,normalFactor);
% end
% 
% 
