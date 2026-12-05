def remove_substrings(strings):
    """Loại bỏ các chuỗi là chuỗi con của chuỗi khác"""
    result = []
    for i, s1 in enumerate(strings):
        is_sub = any(i != j and s1 in s2 for j, s2 in enumerate(strings))
        if not is_sub:
            result.append(s1)
            
    return result


def find_max_overlap(s1, s2):
    """Tìm độ chồng chéo lớn nhất và chuỗi kết quả khi gộp 2 chuỗi"""
    n1 = len(s1)
    n2 = len(s2)
    max_i = 0
    max_j = 0

    for i in range(1, min(n1, n2) + 1):
        if s1[n1 - i:] == s2[:i]:
            max_i = i
        if s1[:i] == s2[n2 - i:]:
            max_j = i

    if max_i == 0 and max_j == 0:
        return 0, ""

    if max_i >= max_j:
        return max_i, s1 + s2[max_i:]
    
    return max_j, s2 + s1[max_j:]


def greedy(strings):
    """Thuật toán Greedy tìm siêu chuỗi xấp xỉ"""
    strings = remove_substrings(strings)
    n = len(strings)
    
    if n == 0:
        return ""
    if n == 1:
        return strings[0]
    
    while n > 1:
        max_overlap = 0
        best_i = 0
        best_j = 0
        best_merge = None

        for i in range(n):
            for j in range(i + 1, n):
                overlap, merged = find_max_overlap(strings[i], strings[j])
                
                if overlap > max_overlap:
                    max_overlap = overlap
                    best_i = i
                    best_j = j
                    best_merge = merged

        n -= 1

        if best_merge:
            strings[best_i] = best_merge
            strings[best_j] = strings[n]
        else:
            strings[0] += strings[n]

    return strings[0]


def main():

    strings = input().split()
    print(len(greedy(strings)))
    print(greedy(strings))
    
if __name__ == "__main__":
    main()