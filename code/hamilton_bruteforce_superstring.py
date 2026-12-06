from itertools import permutations


def remove_substrings(strings):
    """Loại bỏ các chuỗi là chuỗi con của chuỗi khác"""
    result = []
    for i, s1 in enumerate(strings):
        is_sub = any(i != j and s1 in s2 for j, s2 in enumerate(strings))
        if not is_sub:
            result.append(s1)
            
    return result


def calculate_overlap(s1, s2):
    """Trả về độ dài lớn nhất của phần hậu tố s1 khớp với tiền tố s2"""
    start = 0
    while True:
        start = s1.find(s2[:1], start)
        if start == -1:
            return 0
            
        if s2.startswith(s1[start:]):
            return len(s1) - start
            
        start += 1


def brute_hamilton(strings):
    """Thuật toán tìm đường đi Hamilton duyệt mọi hoán vị"""
    strings = list(dict.fromkeys(strings))
    strings = remove_substrings(strings)
    
    if not strings:
        return ""

    n = len(strings)
    if n == 1:
        return strings[0]
    
    matrix = [
        [calculate_overlap(strings[i], strings[j]) if i != j else 0 for j in range(n)]
        for i in range(n)
    ]

    best_path = None
    max_weight = -1

    for path in permutations(range(n)):
        weight = sum(matrix[path[i]][path[i + 1]] for i in range(n - 1))
        
        if weight > max_weight:
            best_path = path
            max_weight = weight

    result = strings[best_path[0]]
    for i in range(n - 1):
        u = best_path[i]
        v = best_path[i + 1]
        overlap = matrix[u][v]
        result += strings[v][overlap:]
        
    return result


def main():

    strings = input().split()
    result = brute_hamilton(strings)
    print(len(result))
    print(result)
    
if __name__ == "__main__":
    main()