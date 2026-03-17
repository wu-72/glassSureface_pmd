function [afterSampledData,afterSumRow,afterSumColumn]=downSamplingNx1(beforeSampledData,sampleDistance,sumRow,sumColumn)
%beforeSampledData为N*3;       sampleDistance为采样间隔，距离多少个点采集一个点；
%sumRow，sumColumn为总计的行和列（排成一列无法采样）

deleteIndex=[];
%赋0的行号
sampleRow=round(1:sampleDistance:sumRow);
afterSumRow=max(size(sampleRow));
deleteRow=1:sumRow;
for mm=1:size(sampleRow,2)
    deleteRow(deleteRow==sampleRow(mm))=[];
end

for i=1:size(deleteRow,2)
    for j=1:sumColumn
          deleteIndex=[deleteIndex,(j-1)*sumRow+deleteRow(i)];
    end
end

%赋0的列号
sampleColumn=round(1:sampleDistance:sumColumn);
afterSumColumn=max(size(sampleColumn));
deleteColumn=1:sumColumn;
for mm=1:size(sampleColumn,2)
    deleteColumn(deleteColumn==sampleColumn(mm))=[];
end

for i=1:size(deleteColumn,2)
  deleteIndex=[deleteIndex,((deleteColumn(i)-1)*sumRow+1):(deleteColumn(i)*sumRow)];
end


beforeSampledData(deleteIndex,:)=[];
afterSampledData=beforeSampledData;

end
