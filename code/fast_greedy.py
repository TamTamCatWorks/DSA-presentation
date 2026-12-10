"""
Efficient greedy overlap-layout: index prefixes, collect all suffix->prefix overlaps >= MIN,
then take edges longest-first (classic greedy), skipping edges that would give a read two
successors/predecessors or close a cycle. Emits an event log of merges.
"""

import collections
import sys
from typing import List, Tuple, Dict, Any

def read_fastq(filepath: str) -> List[str]:
    """
    Đọc file định dạng FASTQ.
    - filepath: Đường dẫn tới file cần đọc.
    Trả về danh sách các chuỗi DNA.
    """
    with open(filepath, 'r') as f:
        return [line.strip() for i, line in enumerate(f) if i % 4 == 1]

def find_overlaps(reads: List[str], min_overlap: int) -> List[Tuple[int, int, int]]:
    """
    Tìm các đoạn chồng lấp (overlap) hợp lệ giữa các chuỗi.
    - reads: Danh sách các chuỗi DNA đầu vào.
    - min_overlap: Độ dài chồng lấp tối thiểu được phép.
    Trả về danh sách các cạnh (overlap_len, i, j).
    """
    prefix_idx = collections.defaultdict(list)
    for j, read in enumerate(reads):
        prefix_idx[read[:min_overlap]].append(j)

    overlaps = []
    for i, read_a in enumerate(reads):
        for start_pos in range(1, len(read_a) - min_overlap + 1):
            suffix = read_a[start_pos:]
            prefix_kmer = suffix[:min_overlap]
            
            for j in prefix_idx.get(prefix_kmer, []):
                if i != j and reads[j].startswith(suffix):
                    overlap_len = len(read_a) - start_pos
                    overlaps.append((overlap_len, i, j))
                    
    return overlaps

def greedy_events(reads: List[str], min_overlap: int = 20) -> Tuple[List[Dict[str, Any]], List[Tuple[str, int, int]], int]:
    """
    Thuật toán tham lam để nối các chuỗi DNA.
    - reads: Danh sách chuỗi DNA đầu vào.
    - min_overlap: Độ dài chồng lấp tối thiểu.
    - right: Mảng lưu chỉ số của chuỗi được ghép vào bên phải (phía sau).
    - left: Mảng lưu chỉ số của chuỗi được ghép vào bên trái (phía trước).
    - events: Danh sách lưu lịch sử các lần ghép nối thành công.
    - contigs: Danh sách các chuỗi lớn sau khi đã ghép hoàn chỉnh.
    """
    edges = find_overlaps(reads, min_overlap)
    edges.sort(key=lambda e: (-e[0], e[1], e[2]))
    
    n = len(reads)
    right = [None] * n
    left = [None] * n
    
    parent = list(range(n))
    
    def find_root(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    contig_lengths = {i: len(reads[i]) for i in range(n)}
    events = []
    
    for overlap_len, a, b in edges:
        if right[a] is not None or left[b] is not None:
            continue
            
        root_a, root_b = find_root(a), find_root(b)
        
        if root_a == root_b:
            continue
            
        right[a] = (b, overlap_len)
        left[b] = a
        parent[root_b] = root_a
        contig_lengths[root_a] += contig_lengths[root_b] - overlap_len
        
        events.append({
            "a": a, 
            "b": b, 
            "ov": overlap_len, 
            "len": contig_lengths[root_a], 
            "root": root_a, 
            "rb": root_b
        })
        
    heads = [i for i in range(n) if left[i] is None]
    contigs = []
    
    for head in heads:
        sequence = reads[head]
        current = head
        read_count = 1
        
        while right[current] is not None:
            nxt, ov_len = right[current]
            sequence += reads[nxt][ov_len:]
            current = nxt
            read_count += 1
            
        contigs.append((sequence, read_count, head))
        
    return events, contigs, len(edges)

def calculate_n50(lengths: List[int]) -> int:
    """
    Tính chỉ số thống kê N50 của quá trình lắp ráp genome.
    - lengths: Danh sách chiều dài của các contigs đã tạo ra.
    Trả về giá trị N50 (chiều dài của contig tại điểm chia đôi tổng chiều dài).
    """
    lengths.sort(reverse=True)
    total_length = sum(lengths)
    running_sum = 0
    for length in lengths:
        running_sum += length
        if running_sum >= total_length / 2.0:
            return length
    return 0

def main():
    """
    Hàm thực thi chính.
    Đọc tham số dòng lệnh, nạp dữ liệu, chạy thuật toán và in báo cáo kết quả.
    """
    min_overlap = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    filepath = '/mnt/user-data/uploads/ads1_week4_reads.fq'
    
    reads = list(dict.fromkeys(read_fastq(filepath)))
    
    events, contigs, num_edges = greedy_events(reads, min_overlap)
    
    contig_lengths = sorted([len(seq) for seq, _, _ in contigs], reverse=True)
    total_len = sum(contig_lengths)
    n50 = calculate_n50(contig_lengths)
    
    print(
        f"min_overlap={min_overlap} edges={num_edges} merges={len(events)} "
        f"contigs={len(contigs)} lengths={contig_lengths[:10]} total={total_len} N50={n50}"
    )
    
    overlaps = [e['ov'] for e in events]
    print(f"overlap of last 10 merges: {overlaps[-10:]}  first 5: {overlaps[:5]}")

if __name__ == "__main__":
    main()