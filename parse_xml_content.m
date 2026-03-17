function all_rows_data = parse_xml_content(xml_content)
% PARSE_XML_CONTENT 解析XML内容，提取Row（行）和Data（单元格）标签
% 输入：xml_content - XML文件内容（字符串）
% 输出：all_rows_data - 单元格数组，每行对应XML的一行，每个元素是单元格内容

    % 步骤1：匹配所有行标签（兼容<Row>/<row>，无ss前缀）
    row_pattern = '(?s)<[Rr]ow[^>]*>.*?</[Rr]ow>';  % (?s)启用DOTALL模式（匹配换行）
    row_matches = regexp(xml_content, row_pattern, 'match');

    % 容错：若未匹配到，尝试带命名空间的行标签（如<ns:Row>）
    if isempty(row_matches)
        fprintf('⚠️  未匹配到<Row>/<row>，尝试带命名空间的标签...\n');
        row_pattern = '(?s)<[^:]+:?[Rr]ow[^>]*>.*?</[^:]+:?[Rr]ow>';
        row_matches = regexp(xml_content, row_pattern, 'match');
        if isempty(row_matches)
            error('❌ 未找到任何行标签！文件不是XML表格格式');
        end
    end
    fprintf('✅ 成功匹配到 %d 行数据\n', length(row_matches));

    % 步骤2：解析每行的单元格标签（<Data>/<data>）
    all_rows_data = cell(length(row_matches), 1);  % 存储所有行的单元格数据
    for i = 1:length(row_matches)
        row_content = row_matches{i};
        % 匹配单元格标签
        data_pattern = '(?s)<[Dd]ata[^>]*>.*?</[Dd]ata>';
        data_matches = regexp(row_content, data_pattern, 'match');

        % 清理每个单元格内容（去标签、空格、特殊符号）
        row_cells = cell(length(data_matches), 1);
        for j = 1:length(data_matches)
            % 1. 去除<Data>标签本身，保留内容
            data_clean = regexprep(data_matches{j}, '(?s)<[Dd]ata[^>]*>|</[Dd]ata>', '');
            % 2. 去除单元格内的HTML标签（如<br>、<b>）
            data_clean = regexprep(data_clean, '(?s)<.*?>', '');
            % 3. 去除所有空格（半角/全角）和制表符
            data_clean = strrep(data_clean, ' ', '');       % 半角空格
            data_clean = strrep(data_clean, char(160), '');  % 全角空格（中文空格）
            data_clean = strrep(data_clean, char(9), '');    % 制表符
            % 4. 去首尾空字符
            data_clean = strtrim(data_clean);

            row_cells{j} = data_clean;
        end
        all_rows_data{i} = row_cells;
    end
end