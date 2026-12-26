% 矩阵生成函数
function [A1, A2, A3] = generate_test_matrices1(m, n, density)
    if nargin < 1, m = 10000; end
    if nargin < 2, n = 3000; end
    if nargin < 3, density = 0.025; end
    
    A1 = sparse(m, n); A2 = sparse(m, n); A3 = sparse(m, n);
    
    for j = 1:n
        xj = sprand(m, 1, density);
        yj = sprand(n, 1, density);
        
        if j <= 20
            c1 = 10000 / (j^2);  % A1: 快速（陡峭）衰减
            c2 = 1000 / j;        % A2: 中速衰减
            c3 = 100 / (j^0.5);    % A3: 慢速（平缓）衰减
        else
            c1 = 1 / (j^2);      % A1 尾部二次方高速衰减
            c2 = 1 / j;          % A2 尾部代数衰减
            c3 = 1 / (j^0.5);    % A3 尾部慢速衰减
        end
        
        A1 = A1 + c1 * (xj * yj');
        A2 = A2 + c2 * (xj * yj');
        A3 = A3 + c3 * (xj * yj');
    end
end