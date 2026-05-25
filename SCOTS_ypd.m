%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%双目SCOTS：CODE:WeiLang,PeideYang 2024
% Measured_Centroid_W = [X,Y,Z] 这个参数本身是用名义面形的，现在换成用双目结果了
% CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, IncidenceVec_C1_used均是N*3矩阵
% 请确保输入不包含任何的Nan，否则请先去除
% Begin!-------------------------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function[Measured_Centroid_W, Gradient, zernikCoef, r, Delta_Z,CCD_Centroid_We] = SCOTS_ypd(Measured_Centroid_W, CCD_Centroid_W, ...
    Screen_Centroid_W, IncidenceVec, Max_itr, baseheight,showpic)
    for itr = 1:Max_itr
        [Gradient_x, Gradient_y] = GetGradientByTriangle(CCD_Centroid_W(:,1),CCD_Centroid_W(:,2),CCD_Centroid_W(:,3),...
        Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3),Screen_Centroid_W(:,1), Screen_Centroid_W(:,2), Screen_Centroid_W(:,3));
        [Z_withoutbias,zernikCoef,r] = get_ReconstructionModal(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Gradient_x, Gradient_y);

%         Z_zonal = get_ReconstructionZonal( Measured_Centroid_W(:,1), Measured_Centroid_W(:,2),Gradient_x, Gradient_y);
        if showpic
                figure;scatter3(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2), Measured_Centroid_W(:,3),"g.");
        %       figure;scatter3(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2),Z_zonal,"b.");
                figure;scatter3(Measured_Centroid_W(:,1), Measured_Centroid_W(:,2),Z_withoutbias,"r.");
        end
        
        if size(Measured_Centroid_W(:,1),1) ~= size(Z_withoutbias,1)
            Z_withoutbias = Measured_Centroid_W(:,3);
        end
        Delta_Z = (baseheight - mean(Z_withoutbias(:)));
        Measured_Centroid_W(:,3) = Z_withoutbias + Delta_Z;
        initialH = sqrt(sum((Measured_Centroid_W - CCD_Centroid_W).^2,2));

        %接下来的重构可以多点数
        [SurfaceMeasuredPoints, ~,nanIndex]=GetTraceCrossPoint2Object_ZernikSurface(CCD_Centroid_W,IncidenceVec,zernikCoef,Delta_Z,r,initialH);
        if ~isempty(nanIndex)
            for ii=1:5%50
                r = r + 0.05;%0.01;
                [SurfaceMeasuredPoints, ~,nanIndex]=GetTraceCrossPoint2Object_ZernikSurface(CCD_Centroid_W,IncidenceVec,zernikCoef,Delta_Z,r,initialH);
                if isempty(nanIndex)
                    warning("GetTraceCrossPoint2Object_ZernikSurface lost samples, r increases by " + num2str(ii*0.05));
                    break;
                end
            end
        end       
        if ~isempty(nanIndex)
            Measured_Centroid_W(nanIndex,:)=[];
            warning("GetTraceCrossPoint2Object_ZernikSurface lost samples, adjusting r is useless");
        end

        if sum((Measured_Centroid_W - SurfaceMeasuredPoints),"all") < 1e-7%1e-10%1e-20
            Measured_Centroid_W= SurfaceMeasuredPoints;    
            Screen_Centroid_W(nanIndex,:)=[];
            CCD_Centroid_W(nanIndex,:)=[];
            IncidenceVec(nanIndex,:)=[];
            break
        end

        % 赋值给下一次迭代
        Measured_Centroid_W = SurfaceMeasuredPoints;
        Screen_Centroid_W(nanIndex,:)=[];
        CCD_Centroid_W(nanIndex,:)=[];
        IncidenceVec(nanIndex,:)=[];


       
    end
    CCD_Centroid_We=CCD_Centroid_W;
    Gradient = [Gradient_x, Gradient_y];
end
