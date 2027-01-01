// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace stellar::detail {
// Single-use external sort. Only the last run may be short, so no directory
// of run offsets or open handle per batch is necessary.
template <class T, class Less>
class OrderedRuns {
  static_assert(std::is_trivially_copyable_v<T>);
  using File = std::unique_ptr<std::FILE, decltype(&std::fclose)>;
  static File create() {
    File f(std::tmpfile(), std::fclose);
    if (!f)
      throw std::runtime_error("Cannot create private stellar scratch");
    return f;
  }
  static void close(File& f) {
    if (std::fclose(f.release()) != 0)
      throw std::runtime_error("Cannot close stellar scratch");
  }
  static void write(std::FILE* f, const T* p, size_t n) {
    if (std::fwrite(p, sizeof(T), n, f) != n || std::ferror(f))
      throw std::runtime_error("Cannot write stellar scratch");
  }
  struct Reader {
    std::FILE* file;
    size_t next, end;
    size_t pos = 0, count = 0;
    std::array<T, 128> block;
    bool more() {
      if (pos < count)
        return true;
      if (next == end)
        return false;
      count = std::min(end - next, block.size());
      if (std::fseek(file, static_cast<long>(next * sizeof(T)), SEEK_SET) ||
          std::fread(block.data(), sizeof(T), count, file) != count ||
          std::ferror(file))
        throw std::runtime_error("Short read from stellar scratch");
      next += count;
      pos = 0;
      return true;
    }
    const T& front() const { return block[pos]; }
    const T& pop() { return block[pos++]; }
  };

 public:
  OrderedRuns(std::vector<T>& buffer, size_t batch, size_t max_records,
              Less less)
      : buffer_(buffer), batch_(batch), max_(max_records), less_(less) {
    if (max_ > SIZE_MAX / 3 || max_ > LONG_MAX / sizeof(T) ||
        batch > buffer.capacity())
      throw std::length_error("Invalid stellar sort budget");
    buffer_.clear();
  }
  void push(const T& value) {
    if (!batch_ || total_ == max_)
      throw std::length_error("Stellar sort resource exhausted");
    if (buffer_.size() == batch_)
      spill();
    buffer_.push_back(value);
    ++total_;
  }
  size_t peak() const { return std::min(batch_, total_); }
  size_t size() const { return total_; }
  size_t passes() const { return passes_; }

  template <class Emit>
  bool finish(Emit emit) {
    if (!file_) {
      std::sort(buffer_.begin(), buffer_.end(), less_);
      for (const auto& value : buffer_)
        if (!emit(value))
          return false;
      return true;
    }
    spill();
    for (size_t width = batch_; width < total_; width *= 2) {
      if (std::fflush(file_.get()))
        throw std::runtime_error("Cannot flush stellar scratch");
      ++passes_;
      const bool final = width >= total_ - width;
      File output(nullptr, std::fclose);
      if (!final)
        output = create();
      for (size_t start = 0; start < total_; start += 2 * width) {
        const auto mid = std::min(start + width, total_);
        Reader a{file_.get(), start, mid, 0, 0, {}};
        Reader b{file_.get(), mid, std::min(start + 2 * width, total_),
                 0,           0,   {}};
        while (a.more() || b.more()) {
          const T& item = !b.more() || (a.more() && less_(a.front(), b.front()))
                              ? a.pop()
                              : b.pop();
          if (final) {
            if (!emit(item))
              return false;
          } else {
            write(output.get(), &item, 1);
          }
        }
      }
      close(file_);
      file_ = std::move(output);
      if (final)
        break;
    }
    return true;
  }

 private:
  void spill() {
    if (!file_)
      file_ = create();
    std::sort(buffer_.begin(), buffer_.end(), less_);
    write(file_.get(), buffer_.data(), buffer_.size());
    buffer_.clear();
  }
  std::vector<T>& buffer_;
  size_t batch_, max_, total_ = 0, passes_ = 0;
  Less less_;
  File file_{nullptr, std::fclose};
};
}  // namespace stellar::detail
