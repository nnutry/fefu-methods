clc; clear;

A = [ 3 -1  0  0  0;
     -1  3 -1  0  0;
      0 -1  3 -1  0;
      0  0 -1  3 -1;
      0  0  0 -1  3];

b = [2; 4; 6; 8; 10];
n = length(b);


B = diag(A);
a = [0; diag(A, -1)];
c = [diag(A, 1); 0];


if all(abs(B) > abs(a) + abs(c))
    disp('Diagonalnoe uslovie - yes!');
else
    warning('Diagonalnoe uslovie - no!');
end

P = zeros(n, 1);
Q = zeros(n, 1);

if abs(B(1)) < 1e-12
  error("Delenie na 0")
endif

P(1) = -c(1) / B(1);
Q(1) = b(1) / B(1);

for i = 2:n
    den  = B(i) + a(i) * P(i-1);

    if abs(den) < 1e-12
      error("Delenie na 0");
    endif

    P(i) = -c(i) / den;
    Q(i) = (b(i) - a(i) * Q(i-1)) / den;
end

x = zeros(n, 1);
x(n) = Q(n);
for i = n-1:-1:1
    if abs(P(i)) > 1
      warning("abs P > 1");
    endif
    x(i) = P(i) * x(i+1) + Q(i);
end

disp('P:');
disp(P');
disp('Q:');
disp(Q');
disp('x:');
disp(x');
norm(A*x - b, inf)
