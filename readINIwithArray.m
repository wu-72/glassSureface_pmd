function iniData = readINIwithArray(iniFilePath)
    % READINIWITHARRAY 读取INI文件，返回各Section下Key-Value映射的结构体
    % 输入：iniFilePath - INI文件完整路径
    % 输出：iniData - 嵌套结构体，iniData.SectionName.KeyName = Value
    
    iniData = struct();
    fid = fopen(iniFilePath, 'r');
    if fid == -1
        error('无法打开INI文件，请检查路径是否正确：%s', iniFilePath);
    end
    
    currentSection = ''; % 记录当前遍历的Section
    while ~feof(fid)
        line = fgetl(fid);
        line = strtrim(line); % 去除首尾空格
        
        % 跳过空行、注释行（;/#开头）
        if isempty(line) || strncmp(line, ';', 1) || strncmp(line, '#', 1)
            continue;
        end
        
        % 匹配Section行（如 [template]）
        sectionMatch = regexp(line, '^\[(.*)\]$', 'tokens');
        if ~isempty(sectionMatch) && ~isempty(sectionMatch{1})
            currentSection = sectionMatch{1}{1};
            % 初始化该Section的结构体（避免字段不存在）
            if ~isfield(iniData, currentSection)
                iniData.(currentSection) = struct();
            end
            continue;
        end
        
        % 匹配Key-Value行（如 template_name = glass01）
        keyValueMatch = regexp(line, '^([^=]+)=(.*)$', 'tokens');
        if ~isempty(keyValueMatch) && ~isempty(keyValueMatch{1}) && ~isempty(currentSection)
            key = strtrim(keyValueMatch{1}{1});   % 提取Key（去空格）
            value = strtrim(keyValueMatch{1}{2}); % 提取Value（去空格）
            
            % 尝试将数值型Value转为数值（如sumRow=29转为数字29）
            if ~isnan(str2double(value))
                value = str2double(value);
            end
            
            % 将Key-Value存入当前Section的结构体
            iniData.(currentSection).(key) = value;
        end
    end
    
    fclose(fid);
end