function [ap, rec, prec] = avgPrecision(y, s)
% Average precision
    [~, ord] = sort(s, 'descend');
    y    = (y(ord) == 1);
    tp   = cumsum(y);
    prec = tp ./ (1:numel(y))';
    rec  = tp / sum(y);
    ap   = sum(prec(y)) / sum(y);
end