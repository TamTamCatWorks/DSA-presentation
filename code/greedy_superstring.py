from itertools import permutations


def remove_substrings(strings):
    """Loại trùng, rồi loại các chuỗi là chuỗi con của chuỗi khác"""
    strings = list(dict.fromkeys(strings))
    result = []
    for i, s1 in enumerate(strings):
        is_sub = any(i != j and s1 in s2 for j, s2 in enumerate(strings))
        if not is_sub:
            result.append(s1)

    return result


def overlap(a, b, k=1):
    """Độ dài hậu tố dài nhất của a trùng với tiền tố của b (tối thiểu k).
    Trả về 0 nếu không có."""
    start = 0
    while True:
        start = a.find(b[:k], start)
        if start == -1:
            return 0

        if b.startswith(a[start:]):
            return len(a) - start

        start += 1


def pick_maximal_overlap(reads, k):
    """Chọn cặp (a, b) có overlap lớn nhất, duyệt mọi cặp có hướng theo thứ tự danh sách.
    So sánh lớn hơn hẳn nên khi bằng nhau, cặp được duyệt trước thắng"""
    best_a, best_b, best_len = None, None, 0
    for a, b in permutations(reads, 2):
        o = overlap(a, b, k)
        if o > best_len:
            best_a, best_b, best_len = a, b, o

    return best_a, best_b, best_len


def greedy(strings, k=1):
    """Thuật toán Greedy tìm siêu chuỗi xấp xỉ"""
    reads = remove_substrings(strings)

    a, b, o = pick_maximal_overlap(reads, k)
    while o > 0:
        reads.remove(a)
        reads.remove(b)
        reads.append(a + b[o:])  # chuỗi gộp được đưa xuống cuối danh sách
        a, b, o = pick_maximal_overlap(reads, k)

    return "".join(reads)  # hết overlap: nối thẳng các chuỗi còn lại


def main():

    strings = input().split()
    result = greedy(strings)
    print(len(result))
    print(result)


if __name__ == "__main__":
    main()