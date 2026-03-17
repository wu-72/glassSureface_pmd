function [xml_content, encoding_used] = read_xml_file(file_path)
% READ_XML_FILE 读取XML格式文件，兼容UTF-8/GBK编码
% 输入：file_path - XML文件完整路径
% 输出：xml_content - XML文件内容（字符串）
%       encoding_used - 实际使用的编码（'UTF-8'或'GBK'）

    % 尝试UTF-8编码读取
    try
        fid = fopen(file_path, 'r', 'n', 'UTF-8');
        if fid == -1
            error('UTF-8编码打开失败');
        end
        xml_content = fread(fid, '*char')';  % 读取并转为字符串
        fclose(fid);
        encoding_used = 'UTF-8';
        fprintf('✅ 用UTF-8编码读取文件，大小：%.2f KB\n', length(xml_content)/1024);
        return;
    catch
        if exist('fid', 'var') && fid ~= -1
            fclose(fid);
        end
    end

    % UTF-8失败，尝试GBK编码（中文XML常用）
    try
        fid = fopen(file_path, 'r', 'n', 'GBK');
        if fid == -1
            error('GBK编码打开失败');
        end
        xml_content = fread(fid, '*char')';
        fclose(fid);
        encoding_used = 'GBK';
        fprintf('✅ 用GBK编码读取文件，大小：%.2f KB\n', length(xml_content)/1024);
        return;
    catch
        if exist('fid', 'var') && fid ~= -1
            fclose(fid);
        end
        error('❌ 所有编码读取失败！请检查文件路径或文件是否损坏');
    end
end