%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 输入XYZ点云数据优化位姿，使得RMSE最小，针对双目点云定位不精确问题进行再一次
% 系统优化。通过GT数据对系统参数进行优化，由于偏折术重复性精度较高，这样优化后
% 测量精度得以大幅提升。
% 
% Input:
% init_params:初始估计参数 (1*K)
%              如果优化S/C/W,K=6分别是：
%                [平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴]
%              如果优化SC,K=12分别是：
%              S:[平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴,...
%              C:平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴]
%              如果优化SW,K=12分别是：
%              S:[平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴,...
%              W:平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴]
%              如果优化CW,K=12分别是：
%              C:[平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴,...
%              W:平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴]
%              如果优化SCW,K=18分别是：
%              S:[平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴,...
%              C:平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴,...
%              W:平移x, 平移y, 平移z, 旋转绕x轴, 旋转绕y轴, 旋转绕z轴]
% 
% type: GT类型，workpiece/plane (str)
% 
% ub/lb: 参数的上下界，推荐平移+-5,旋转+-0.2 (1*K)
% 
% optimiseobj:优化目标 S/C/W/SC/SW/CW/SCW (str)
% 
% utils:cell，存储需要的参数，包括以下内容
% {XYZ_bino, GT, CCD_Centroid_W1_used, Screen_Centroid_W_C1_used, ...
% Camera_Center_W1, Max_itr},其中：
% XYZ_bino：双目得到的初始曲面世界坐标点 (N*3)
% GT：真实值 (M*3)
% CCD_Centroid_W1_used：CCD1的像素世界坐标 (N*3)
% Screen_Centroid_W_C1_used：屏幕对应点的世界坐标 (N*3)
% Camera_Center_W1：相机1光心 (1*3)
% Max_itr：SCOTS最大迭代次数 (int)
% 
% Output：
% optimized_params：系统位姿参数
% 
% Author :PeideYang / 20240625 / ver 1.0.0
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function optimized_params = optimize_XYZ4SCOTS(utils, init_params, lb, ub, optimiseObj, type)
    %% 解析参数
    XYZ_bino =  utils{1};
    GT =  utils{2};
    CCD_Centroid_W = utils{3};
    Screen_Centroid_W = utils{4};
    Camera_Center = utils{5};
    Max_itr = utils{6};
    if ~isa(XYZ_bino, 'pointCloud')
        XYZ_bino = pointCloud(XYZ_bino);
    end
    if ~isa(CCD_Centroid_W, 'pointCloud')
        CCD_Centroid_W = pointCloud(CCD_Centroid_W);
    end
    if ~isa(Screen_Centroid_W, 'pointCloud')
        Screen_Centroid_W = pointCloud(Screen_Centroid_W);
    end
    if ~isa(Camera_Center, 'pointCloud')
        Camera_Center = pointCloud(Camera_Center);
    end
    %% 优化
    switch sort(lower(optimiseObj)) 
        case 's'
            options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter-detailed', 'MaxFunctionEvaluations', 150,'StepTolerance', 1e-4);
            optimized_params = fmincon(@(params) objective_function_S(params), init_params, [], [], [], [], lb, ub, [], options);
        case 'c'
            options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter-detailed', 'MaxFunctionEvaluations', 150,'StepTolerance', 1e-4);
            optimized_params = fmincon(@(params) objective_function_C(params), init_params, [], [], [], [], lb, ub, [], options);
        case 'w'
            options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter-detailed', 'MaxFunctionEvaluations', 150,'StepTolerance', 1e-4);
            optimized_params = fmincon(@(params) objective_function_W(params), init_params, [], [], [], [], lb, ub, [], options);
        case 'cs'
            options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter-detailed', 'MaxFunctionEvaluations', 300,'StepTolerance', 1e-4);
            optimized_params = fmincon(@(params) objective_function_SC(params), init_params, [], [], [], [], lb, ub, [], options);
        case 'sw'
            options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter-detailed', 'MaxFunctionEvaluations', 300,'StepTolerance', 1e-4);
            optimized_params = fmincon(@(params) objective_function_SW(params), init_params, [], [], [], [], lb, ub, [], options);
        case 'cw'
            options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter-detailed', 'MaxFunctionEvaluations', 300,'StepTolerance', 1e-4);
            optimized_params = fmincon(@(params) objective_function_CW(params), init_params, [], [], [], [], lb, ub, [], options);
        case 'csw'
            options = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter-detailed', 'MaxFunctionEvaluations', 500,'StepTolerance', 1e-4);
            optimized_params = fmincon(@(params) objective_function_SCW(params), init_params, [], [], [], [], lb, ub, [], options);
        otherwise
            error('optimiseObj is unrecognized');
    end
    
   %% Utils
   function loss = objective_function_S(params)
        Measured_Centroid_W = XYZ_bino.Location;
        % 双目点云刚体变换
        transformed_screen = transformPointCloud(Screen_Centroid_W, params); % 变换        
        IncidenceVec = get_IncidenceVec_ypd(Camera_Center.Location, CCD_Centroid_W.Location);
        % SCOTS（在位姿很离谱的时候，SCOTS会报错）
        try
            baseheight = mean(Measured_Centroid_W(:,3));
            [Measured_Centroid_W, ~, ~, ~, ~] = SCOTS_ypd(Measured_Centroid_W, CCD_Centroid_W.Location, transformed_screen.Location, IncidenceVec, Max_itr, baseheight);
            % 计算误差
            [RMS_iter, PV_iter] = validation_ypd(Measured_Centroid_W, GT, type, 1, 0); %workpiece plane %优化法太慢了
            loss = 1*RMS_iter + 0.00*PV_iter;
        catch
            loss = 5;
        end
    end

    function loss = objective_function_C(params)
        Measured_Centroid_W = XYZ_bino.Location;
        % 双目点云刚体变换
        transformed_cam = transformPointCloud(CCD_Centroid_W, params); % 变换
        transformed_cc = transformPointCloud(Camera_Center, params); % 变换
        IncidenceVec = get_IncidenceVec_ypd(transformed_cc.Location, transformed_cam.Location);
        % SCOTS（在位姿很离谱的时候，SCOTS会报错）
        try
            baseheight = mean(Measured_Centroid_W(:,3));
            Measured_Centroid_W = SCOTS_ypd(Measured_Centroid_W, transformed_cam.Location, Screen_Centroid_W.Location, IncidenceVec, Max_itr, baseheight);
            [RMS_iter, PV_iter] = validation_ypd(Measured_Centroid_W, GT, type, 1, 0); %workpiece plane %优化法太慢了
            % 计算loss
            loss = 1*RMS_iter + 0.00*PV_iter;
        catch
            loss = 5;
        end
    end

    function loss = objective_function_W(params)
        % 刚体变换
        transformed_pc = transformPointCloud(XYZ_bino, params); % 变换
        transformed_pc = transformed_pc.Location;
        IncidenceVec = get_IncidenceVec_ypd(Camera_Center.Location, CCD_Centroid_W.Location);
        % SCOTS（在位姿很离谱的时候，SCOTS会报错）
        try
            baseheight = mean(transformed_pc(:,3));
            transformed_pc = SCOTS_ypd(transformed_pc, CCD_Centroid_W.Location, Screen_Centroid_W.Location, IncidenceVec, Max_itr, baseheight);
            [RMS_iter, PV_iter] = validation_ypd(transformed_pc, GT, type, 1, 0);
            % 计算loss
            loss = 1*RMS_iter + 0.00*PV_iter;
        catch
            loss = 5;
        end
    end

    function loss = objective_function_SW(params)
        % 双目点云刚体变换
        transformed_screen = transformPointCloud(Screen_Centroid_W, params(1:6));
        transformed_pc = transformPointCloud(XYZ_bino, params(7:12));
        Measured_Centroid_W = transformed_pc.Location;
        IncidenceVec = get_IncidenceVec_ypd(Camera_Center.Location, CCD_Centroid_W.Location);
        try
            baseheight = mean(Measured_Centroid_W(:,3));
            Measured_Centroid_W = SCOTS_ypd(Measured_Centroid_W, CCD_Centroid_W.Location, transformed_screen.Location, IncidenceVec, Max_itr, baseheight);
            % 计算误差
            [RMS_iter, PV_iter] = validation_ypd(Measured_Centroid_W, GT, type, 1, 0); %workpiece plane %优化法太慢了
            % 计算loss
            loss = 1*RMS_iter + 0.00*PV_iter;
        catch
            loss = 5;
        end
    end

    function loss = objective_function_SC(params)
        Measured_Centroid_W = XYZ_bino.Location;
        % 双目点云刚体变换
        transformed_screen = transformPointCloud(Screen_Centroid_W, params(1:6)); % 变换
        transformed_cam = transformPointCloud(CCD_Centroid_W, params(7:12)); % 变换
        transformed_cc = transformPointCloud(Camera_Center, params(7:12)); % 变换
        IncidenceVec = get_IncidenceVec_ypd(transformed_cc.Location, transformed_cam.Location);
        try
            baseheight = mean(Measured_Centroid_W(:,3));
            Measured_Centroid_W = SCOTS_ypd(Measured_Centroid_W, transformed_cam.Location, transformed_screen.Location, IncidenceVec, Max_itr, baseheight);
            % 计算误差
            [RMS_iter, PV_iter] = validation_ypd(Measured_Centroid_W, GT, type, 1, 0); %workpiece plane %优化法太慢了
            % 计算loss
            loss = 1*RMS_iter + 0.00*PV_iter;
        catch
            loss = 5;
        end
    end

    function loss = objective_function_CW(params)
        % 双目点云刚体变换
        transformed_cam = transformPointCloud(CCD_Centroid_W, params(1:6)); % 变换
        transformed_cc = transformPointCloud(Camera_Center, params(1:6)); % 变换
        transformed_pc = transformPointCloud(XYZ_bino, params(7:12)); % 变换
        Measured_Centroid_W = transformed_pc.Location;
        IncidenceVec = get_IncidenceVec_ypd(transformed_cc.Location, transformed_cam.Location);
        try
            baseheight = mean(Measured_Centroid_W(:,3));
            Measured_Centroid_W = SCOTS_ypd(Measured_Centroid_W, transformed_cam.Location, Screen_Centroid_W.Location, IncidenceVec, Max_itr, baseheight);
            % 计算误差
            [RMS_iter, PV_iter] = validation_ypd(Measured_Centroid_W, GT, type, 1, 0); %workpiece plane %优化法太慢了
            loss = 1*RMS_iter + 0.00*PV_iter;
        catch
            loss = 5;
        end
    end

    function loss = objective_function_SCW(params)
        % 双目点云刚体变换
        transformed_screen = transformPointCloud(Screen_Centroid_W, params(1:6)); 
        transformed_cam = transformPointCloud(CCD_Centroid_W, params(7:12)); 
        transformed_cc = transformPointCloud(Camera_Center, params(7:12)); 
        transformed_pc = transformPointCloud(XYZ_bino, params(13:18)); 
        Measured_Centroid_W = transformed_pc.Location;
        IncidenceVec = get_IncidenceVec_ypd(transformed_cc.Location, transformed_cam.Location);
        % SCOTS并计算面型误差
        try
            baseheight = mean(Measured_Centroid_W(:,3));
            [Measured_Centroid_W, ~, ~, ~, ~] = SCOTS_ypd(Measured_Centroid_W, transformed_cam.Location, transformed_screen.Location, IncidenceVec, Max_itr, baseheight);
            % 计算误差
            [RMS_iter, PV_iter] = validation_ypd(Measured_Centroid_W, GT, type, 1, 0); %workpiece plane %优化法太慢了
            % 计算loss
            loss = 1*RMS_iter + 0.00*PV_iter;
        catch
            loss = 5;
        end
    end


end