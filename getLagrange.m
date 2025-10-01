function y = getLagrange(x, x0)
    y = 2/(x0(1)-x0(2))*x - 1 -(2*x0(2)/(x0(1)-x0(2)));
