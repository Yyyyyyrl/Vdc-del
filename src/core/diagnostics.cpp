#include "vdc/diagnostics.h"

#include <ostream>
#include <utility>

namespace vdc {

void DiagnosticCollector::report(const Diagnostic& diagnostic)
{
    diagnostics_.push_back(diagnostic);
}

bool DiagnosticCollector::empty() const noexcept
{
    return diagnostics_.empty();
}

std::size_t DiagnosticCollector::size() const noexcept
{
    return diagnostics_.size();
}

const std::vector<Diagnostic>& DiagnosticCollector::diagnostics() const noexcept
{
    return diagnostics_;
}

std::vector<Diagnostic> DiagnosticCollector::take()
{
    std::vector<Diagnostic> result = std::move(diagnostics_);
    diagnostics_.clear();
    return result;
}

void DiagnosticCollector::clear() noexcept
{
    diagnostics_.clear();
}

const char* diagnostic_severity_label(DiagnosticSeverity severity) noexcept
{
    switch (severity) {
    case DiagnosticSeverity::Info:
        return "Info";
    case DiagnosticSeverity::Warning:
        return "Warning";
    case DiagnosticSeverity::Error:
        return "Error";
    }
    return "Unknown";
}

void render_diagnostic(std::ostream& output, const Diagnostic& diagnostic)
{
    output << diagnostic_severity_label(diagnostic.severity) << " ["
           << diagnostic.code << "]: " << diagnostic.message << '\n';
    for (const std::string& context : diagnostic.context) {
        output << "  " << context << '\n';
    }
}

void render_diagnostics(
    std::ostream& output,
    const std::vector<Diagnostic>& diagnostics)
{
    for (const Diagnostic& diagnostic : diagnostics) {
        render_diagnostic(output, diagnostic);
    }
}

} // namespace vdc
