#ifndef VDC_DIAGNOSTICS_H
#define VDC_DIAGNOSTICS_H

#include <cstddef>
#include <iosfwd>
#include <string>
#include <vector>

namespace vdc {

enum class DiagnosticSeverity {
    Info,
    Warning,
    Error,
};

struct Diagnostic {
    DiagnosticSeverity severity = DiagnosticSeverity::Info;
    std::string code;
    std::string message;
    std::vector<std::string> context;
};

class DiagnosticSink {
public:
    virtual ~DiagnosticSink() = default;
    virtual void report(const Diagnostic& diagnostic) = 0;
};

// Run-local sink used by library entry points that return their diagnostics to
// a caller. Diagnostics retain their emission order and context order.
class DiagnosticCollector final : public DiagnosticSink {
public:
    void report(const Diagnostic& diagnostic) override;

    [[nodiscard]] bool empty() const noexcept;
    [[nodiscard]] std::size_t size() const noexcept;
    [[nodiscard]] const std::vector<Diagnostic>& diagnostics() const noexcept;
    [[nodiscard]] std::vector<Diagnostic> take();
    void clear() noexcept;

private:
    std::vector<Diagnostic> diagnostics_;
};

[[nodiscard]] const char* diagnostic_severity_label(
    DiagnosticSeverity severity) noexcept;

// The stream helpers deliberately do not add a leading or trailing blank line.
// This keeps presentation policy at the application boundary while providing
// one deterministic representation for command-line and test consumers.
void render_diagnostic(std::ostream& output, const Diagnostic& diagnostic);
void render_diagnostics(
    std::ostream& output,
    const std::vector<Diagnostic>& diagnostics);

} // namespace vdc

#endif // VDC_DIAGNOSTICS_H
