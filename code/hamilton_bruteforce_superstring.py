"""
Brute-force Shortest Superstring Problem (SSP) solver.
Removes substrings, calculates suffix-prefix overlaps, and finds the 
maximum weight Hamiltonian path by checking all permutations of the strings.
"""

from itertools import permutations
from typing import List

def remove_substrings(strings: List[str]) -> List[str]:
    """
    Loại bỏ các chuỗi là chuỗi con của các chuỗi khác trong danh sách.
    - strings: Danh sách các chuỗi đầu vào.
    Trả về danh sách các chuỗi đã được lọc độc lập.
    """
    filtered_strings = []
    for i, current_str in enumerate(strings):
        is_substring = any(i != j and current_str in other_str for j, other_str in enumerate(strings))
        if not is_substring:
            filtered_strings.append(current_str)
            
    return filtered_strings

def calculate_overlap(left_str: str, right_str: str) -> int:
    """
    Tính độ dài lớn nhất của phần hậu tố (suffix) của chuỗi bên trái 
    khớp với tiền tố (prefix) của chuỗi bên phải.
    - left_str: Chuỗi đứng trước (bên trái).
    - right_str: Chuỗi đứng sau (bên phải).
    Trả về độ dài đoạn chồng lấp (overlap).
    """
    start_idx = 0
    while True:
        start_idx = left_str.find(right_str[:1], start_idx)
        if start_idx == -1:
            return 0
            
        if right_str.startswith(left_str[start_idx:]):
            return len(left_str) - start_idx
            
        start_idx += 1

def brute_hamilton(strings: List[str]) -> str:
    """
    Thuật toán tìm chuỗi cha ngắn nhất (Shortest Superstring) bằng cách 
    duyệt qua mọi hoán vị (đường đi Hamilton có trọng số chồng lấp lớn nhất).
    - strings: Danh sách các chuỗi DNA/văn bản cần ghép.
    Trả về chuỗi kết quả sau khi ghép nối tối ưu nhất.
    """
    unique_strings = list(dict.fromkeys(strings))
    processed_strings = remove_substrings(unique_strings)
    
    if not processed_strings:
        return ""

    num_strings = len(processed_strings)
    if num_strings == 1:
        return processed_strings[0]
    
    overlap_matrix = [
        [calculate_overlap(processed_strings[i], processed_strings[j]) if i != j else 0 for j in range(num_strings)]
        for i in range(num_strings)
    ]

    best_path = None
    max_overlap_weight = -1

    for current_path in permutations(range(num_strings)):
        current_weight = sum(overlap_matrix[current_path[i]][current_path[i + 1]] for i in range(num_strings - 1))
        
        if current_weight > max_overlap_weight:
            best_path = current_path
            max_overlap_weight = current_weight

    result_superstring = processed_strings[best_path[0]]
    for i in range(num_strings - 1):
        left_node = best_path[i]
        right_node = best_path[i + 1]
        overlap_len = overlap_matrix[left_node][right_node]
        result_superstring += processed_strings[right_node][overlap_len:]
        
    return result_superstring

def main() -> None:
    """
    Hàm thực thi chính.
    Đọc dữ liệu mảng chuỗi từ input, thực thi thuật toán và in ra 
    chiều dài cùng nội dung của chuỗi cha ngắn nhất.
    """
    try:
        input_strings = input().split()
        if not input_strings:
            return
            
        result = brute_hamilton(input_strings)
        print(len(result))
        print(result)
    except EOFError:
        pass

if __name__ == "__main__":
    main()