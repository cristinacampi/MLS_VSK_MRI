function T = scoresTable(scores_cell, colName, method,scaleFunction)
    
    %scores_cell = scores_cell';
    %T = table();
    %for i = 1:length(scores_cell)
   
    %    T = [T;cell2table(scores_cell{i})];

    %end
    scores_mat = cell2mat(scores_cell');
    T = array2table(scores_mat);
    T.Properties.VariableNames = colName;

    method_rep = repmat(method',size(T,1)/size(method,2),1);
    new_col1 = table(method_rep(:), 'VariableNames', {'interp2Method'});
    T = [new_col1 T]; 
    
    scaleFunction_rep = repmat(scaleFunction, size(T,1)/size(scaleFunction,2),1);
    new_col2 = table(scaleFunction_rep(:), 'VariableNames', {'ScaleFunction'});
    T = [new_col2 T];
    
    %T = sortrows(T,"ScaleFunction","descend");
    
end