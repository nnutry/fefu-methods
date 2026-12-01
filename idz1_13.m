A = [2, 3, 5, -2, 1;
     4, 1, -1, 3, 6;
     1, 5, 2, 4, -2;
     3, -2, 4, 6, 1;
     5, 1, 3, 2, 7];

##A = [0, 3, 5, -2, 1;
##     0, 1, -1, 3, 6;
##     0, 5, 2, 4, -2;
##     0, -2, 4, 6, 1;
##     0, 1, 3, 2, 7];

B = [7; 24; 19; 19; 23];

AB = [A, B];
n = size(A,1);
swaps = 0;

# ==========
operations = 0;

# Формат дробей
format short


# ---- Задание 1 - Метод Гаусса ----

# -- ПРЯМОЙ ХОД --

# Перебор столбцов
for i = 1 : 1 : (n-1)
  i; # Номер столбца
  max_val = AB(i, i);
  max_ind= i;
  # Ищет максимум под главной диагональю
  for k = i : 1 : n
    if abs(max_val) < abs(AB(k,i))
      max_val = AB(k,i);
      max_ind = k;
    endif
  endfor

  # ----------------------------
  # Проверка на то, что ведущий элемент = 0. Если так - завершение программы
  if abs(max_val) < 1e-12
    error("det   = 0!!!!!!")
  endif

  # Свап
  if max_ind != i
    AB([i, max_ind],:) = AB([max_ind, i],:);
    swaps++;
  endif

  # Обнуление темы под диагональю
  for k = i + 1 : 1 : n
    if abs(AB(k,i)) > 1e-12
      # Обнуление :(
      coef = AB(k, i) / AB(i, i);

      operations = operations + 1;

      AB(k, :) = AB(k, :) - AB(i,:) * coef;

      operations = operations + 2 * (n + 1 - i);
    endif
  endfor
endfor

# -- Проверка последнего ведущего элемента
if abs(AB(n,n)) < 1e-12
  error("det = 0!");
endif


# -- ОБРАТНЫЙ ХОД --

xs = zeros(n, 1);
AB

# Перебор строк
for i = n : -1: 1
  # Сумма известных переменных
  sum = 0;
  for ech = n : -1 : i+1
    sum = sum + AB(i, ech) * xs(ech, 1);

    operations = operations + 2;
  endfor

  xs(i) = (AB(i, n+1) - sum )/ AB(i, i);

  operations = operations + 2;

  xs;
endfor
xs

# ---- Задание 3 - Определитель ----
# Вычисление определителя
# У треугольной матрицы det = произведению диагональных элементов
# Каждый свап менял знак, так что (-1) на количество свапов
# AB(:, 1:n) берет АБ без последнего столбца, который бы Б

d = (-1)^swaps * prod(diag(AB(:, 1:n)))

# --- Счетчик: произведение n диагональных элементов = (n-1) умножений ---
operations = operations + (n - 1);


# ---- Вычисление невязки ----
R = norm(A*xs-B, inf)

# ===== Вывод количества операций =====
disp("Количество арифметических операций:")
disp(operations)
