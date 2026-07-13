#ifndef VDC_DIAGNOSTICS_H
#define VDC_DIAGNOSTICS_H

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

} // namespace vdc

#endif // VDC_DIAGNOSTICS_H
