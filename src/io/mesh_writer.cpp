#include "io/mesh_writer_internal.h"

#include "vdc/error.h"

#include <array>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <exception>
#include <fcntl.h>
#include <iomanip>
#include <locale>
#include <ostream>
#include <streambuf>
#include <string>
#include <system_error>
#include <utility>
#include <vector>
#include <unistd.h>

namespace vdc::io::detail {
namespace {

Error incomplete_mesh_error(std::string message, std::vector<std::string> context)
{
    return Error{ErrorCode::IncompleteMesh, std::move(message), std::move(context)};
}

Error output_error(
    const std::filesystem::path& target,
    const std::filesystem::path& temporary,
    std::string operation,
    std::string detail = {})
{
    std::vector<std::string> context{
        "path=" + target.string(),
        "operation=" + std::move(operation),
    };
    if (!temporary.empty()) {
        context.push_back("temporary_path=" + temporary.string());
    }
    if (!detail.empty()) {
        context.push_back("detail=" + std::move(detail));
    }
    return Error{
        ErrorCode::OutputWriteFailed,
        "Failed to write mesh output",
        std::move(context)};
}

Result<void> validate_mesh(const Mesh& mesh)
{
    for (std::size_t vertex_index = 0; vertex_index < mesh.vertices.size();
         ++vertex_index) {
        const Point3d& vertex = mesh.vertices[vertex_index];
        if (!std::isfinite(vertex.x) || !std::isfinite(vertex.y) ||
            !std::isfinite(vertex.z)) {
            return incomplete_mesh_error(
                "Mesh contains a non-finite vertex",
                {"vertex=" + std::to_string(vertex_index)});
        }
    }

    const std::uint64_t vertex_count =
        static_cast<std::uint64_t>(mesh.vertices.size());
    for (std::size_t triangle_index = 0; triangle_index < mesh.triangles.size();
         ++triangle_index) {
        const auto& triangle = mesh.triangles[triangle_index];
        for (std::size_t corner = 0; corner < triangle.size(); ++corner) {
            if (triangle[corner] >= vertex_count) {
                return incomplete_mesh_error(
                    "Mesh triangle contains an out-of-range vertex index",
                    {
                        "triangle=" + std::to_string(triangle_index),
                        "corner=" + std::to_string(corner),
                        "index=" + std::to_string(triangle[corner]),
                        "vertex_count=" + std::to_string(vertex_count),
                    });
            }
        }
        if (triangle[0] == triangle[1] || triangle[1] == triangle[2] ||
            triangle[0] == triangle[2]) {
            return incomplete_mesh_error(
                "Mesh triangle repeats a vertex index",
                {"triangle=" + std::to_string(triangle_index)});
        }
    }
    return Result<void>{};
}

std::filesystem::path temporary_path_for(
    const std::filesystem::path& target,
    unsigned int attempt)
{
    const std::filesystem::path directory = target.has_parent_path()
                                                ? target.parent_path()
                                                : std::filesystem::path{"."};
    std::string filename = target.filename().string();
    if (filename.empty()) {
        filename = "mesh";
    }

    return directory /
           ("." + filename + ".tmp." + std::to_string(::getpid()) + "." +
            std::to_string(attempt));
}

class FileStreamBuffer final : public std::streambuf {
public:
    explicit FileStreamBuffer(std::FILE* file) noexcept : file_(file)
    {
        setp(buffer_.data(), buffer_.data() + buffer_.size());
        (void)std::setvbuf(file_, nullptr, _IONBF, 0);
    }

    FileStreamBuffer(const FileStreamBuffer&) = delete;
    FileStreamBuffer& operator=(const FileStreamBuffer&) = delete;

    ~FileStreamBuffer() override { (void)close(); }

    int close() noexcept
    {
        if (file_ == nullptr) {
            return 0;
        }
        const int flush_result = sync();
        std::FILE* file = std::exchange(file_, nullptr);
        const int close_result = std::fclose(file);
        return flush_result == 0 && close_result == 0 ? 0 : EOF;
    }

protected:
    int_type overflow(int_type character) override
    {
        if (flush_buffer() != 0) {
            return traits_type::eof();
        }
        if (!traits_type::eq_int_type(character, traits_type::eof())) {
            *pptr() = traits_type::to_char_type(character);
            pbump(1);
        }
        return traits_type::not_eof(character);
    }

    std::streamsize xsputn(const char_type* data, std::streamsize count) override
    {
        if (file_ == nullptr || count <= 0) {
            return 0;
        }

        const std::streamsize original_count = count;
        while (count > 0) {
            const std::streamsize available = epptr() - pptr();
            if (count <= available) {
                std::memcpy(
                    pptr(), data, static_cast<std::size_t>(count));
                pbump(static_cast<int>(count));
                return original_count;
            }

            if (available > 0) {
                std::memcpy(
                    pptr(), data, static_cast<std::size_t>(available));
                pbump(static_cast<int>(available));
                data += available;
                count -= available;
            }
            if (flush_buffer() != 0) {
                return original_count - count;
            }

            if (count >= static_cast<std::streamsize>(buffer_.size())) {
                const std::size_t requested = static_cast<std::size_t>(count);
                const std::size_t written =
                    std::fwrite(data, sizeof(char_type), requested, file_);
                data += written;
                count -= static_cast<std::streamsize>(written);
                if (written != requested) {
                    return original_count - count;
                }
            }
        }
        return original_count;
    }

    int sync() override
    {
        return file_ != nullptr && flush_buffer() == 0 &&
                       std::fflush(file_) == 0
                   ? 0
                   : -1;
    }

private:
    int flush_buffer() noexcept
    {
        if (file_ == nullptr) {
            return -1;
        }
        const std::size_t count = static_cast<std::size_t>(pptr() - pbase());
        if (count != 0 &&
            std::fwrite(pbase(), sizeof(char_type), count, file_) != count) {
            return -1;
        }
        setp(buffer_.data(), buffer_.data() + buffer_.size());
        return 0;
    }

    std::array<char_type, 8192> buffer_{};
    std::FILE* file_;
};

class FileGuard {
public:
    explicit FileGuard(std::FILE* file) noexcept : file_(file) {}

    FileGuard(const FileGuard&) = delete;
    FileGuard& operator=(const FileGuard&) = delete;

    ~FileGuard()
    {
        if (file_ != nullptr) {
            (void)std::fclose(file_);
        }
    }

    void release() noexcept { file_ = nullptr; }

private:
    std::FILE* file_;
};

class TemporaryOutput {
public:
    TemporaryOutput(std::filesystem::path path, std::FILE* file)
        : path_(std::move(path)), buffer_(file), stream_(&buffer_)
    {
    }

    TemporaryOutput(const TemporaryOutput&) = delete;
    TemporaryOutput& operator=(const TemporaryOutput&) = delete;

    ~TemporaryOutput()
    {
        (void)buffer_.close();
        if (!released_) {
            std::error_code ignored;
            std::filesystem::remove(path_, ignored);
        }
    }

    [[nodiscard]] std::ostream& stream() noexcept { return stream_; }
    [[nodiscard]] int close() noexcept { return buffer_.close(); }
    void release() noexcept { released_ = true; }

private:
    std::filesystem::path path_;
    FileStreamBuffer buffer_;
    std::ostream stream_;
    bool released_ = false;
};

} // namespace

void write_mesh_records(std::ostream& output, const Mesh& mesh)
{
    output << std::fixed << std::setprecision(8);
    for (const Point3d& vertex : mesh.vertices) {
        output << vertex.x << ' ' << vertex.y << ' ' << vertex.z << '\n';
    }
    for (const auto& triangle : mesh.triangles) {
        output << "3 " << triangle[0] << ' ' << triangle[1] << ' ' << triangle[2]
               << '\n';
    }
}

Result<void> write_mesh_atomically(
    const std::filesystem::path& path,
    const Mesh& mesh,
    MeshStreamWriter write_stream)
{
    constexpr unsigned int max_temporary_attempts = 128;
    std::filesystem::path temporary;
    try {
        const Result<void> validation = validate_mesh(mesh);
        if (!validation) {
            return validation.error();
        }
        if (write_stream == nullptr) {
            return output_error(path, {}, "select mesh writer", "writer is null");
        }

        int descriptor = -1;
        for (unsigned int attempt = 0; attempt < max_temporary_attempts;
             ++attempt) {
            temporary = temporary_path_for(path, attempt);
            int flags = O_WRONLY | O_CREAT | O_EXCL;
#ifdef O_CLOEXEC
            flags |= O_CLOEXEC;
#endif
            descriptor = ::open(temporary.c_str(), flags, 0666);
            if (descriptor >= 0) {
                break;
            }

            const int open_error = errno;
            if (open_error != EEXIST) {
                return output_error(
                    path,
                    temporary,
                    "create temporary file",
                    std::error_code(open_error, std::generic_category()).message());
            }
        }
        if (descriptor < 0) {
            return output_error(
                path,
                temporary,
                "create temporary file",
                "temporary name collision retry limit exceeded");
        }

        std::FILE* file = ::fdopen(descriptor, "wb");
        if (file == nullptr) {
            const int stream_error = errno;
            (void)::close(descriptor);
            std::error_code ignored;
            std::filesystem::remove(temporary, ignored);
            return output_error(
                path,
                temporary,
                "open temporary stream",
                std::error_code(stream_error, std::generic_category()).message());
        }

        FileGuard file_guard(file);
        TemporaryOutput temporary_file(temporary, file);
        file_guard.release();
        std::ostream& output = temporary_file.stream();
        output.imbue(std::locale::classic());

        write_stream(output, mesh);
        if (!output) {
            return output_error(path, temporary, "write temporary file");
        }

        output.flush();
        if (!output) {
            return output_error(path, temporary, "flush temporary file");
        }

        if (temporary_file.close() != 0) {
            return output_error(path, temporary, "close temporary file");
        }

        std::error_code rename_error;
        std::filesystem::rename(temporary, path, rename_error);
        if (rename_error) {
            return output_error(
                path,
                temporary,
                "rename temporary file",
                rename_error.message());
        }

        temporary_file.release();
        return Result<void>{};
    } catch (const std::exception& exception) {
        return output_error(path, temporary, "write mesh", exception.what());
    } catch (...) {
        return output_error(path, temporary, "write mesh", "unknown exception");
    }
}

} // namespace vdc::io::detail
