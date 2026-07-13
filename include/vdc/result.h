#ifndef VDC_RESULT_H
#define VDC_RESULT_H

#include "vdc/error.h"

#include <type_traits>
#include <utility>
#include <variant>

namespace vdc {

template <typename T>
class Result {
    static_assert(!std::is_void_v<T>, "Use Result<void> for operations without a value");

public:
    Result(const T& value) : storage_(value) {}
    Result(T&& value) : storage_(std::move(value)) {}
    Result(const Error& error) : storage_(error) {}
    Result(Error&& error) : storage_(std::move(error)) {}

    [[nodiscard]] bool has_value() const noexcept
    {
        return std::holds_alternative<T>(storage_);
    }

    [[nodiscard]] explicit operator bool() const noexcept { return has_value(); }

    [[nodiscard]] T& value() & { return std::get<T>(storage_); }
    [[nodiscard]] const T& value() const& { return std::get<T>(storage_); }
    [[nodiscard]] T&& value() && { return std::get<T>(std::move(storage_)); }

    [[nodiscard]] Error& error() & { return std::get<Error>(storage_); }
    [[nodiscard]] const Error& error() const& { return std::get<Error>(storage_); }
    [[nodiscard]] Error&& error() && { return std::get<Error>(std::move(storage_)); }

private:
    std::variant<T, Error> storage_;
};

template <>
class Result<void> {
public:
    Result() : storage_(std::monostate{}) {}
    Result(const Error& error) : storage_(error) {}
    Result(Error&& error) : storage_(std::move(error)) {}

    [[nodiscard]] bool has_value() const noexcept
    {
        return std::holds_alternative<std::monostate>(storage_);
    }

    [[nodiscard]] explicit operator bool() const noexcept { return has_value(); }

    void value() const { (void)std::get<std::monostate>(storage_); }

    [[nodiscard]] Error& error() & { return std::get<Error>(storage_); }
    [[nodiscard]] const Error& error() const& { return std::get<Error>(storage_); }
    [[nodiscard]] Error&& error() && { return std::get<Error>(std::move(storage_)); }

private:
    std::variant<std::monostate, Error> storage_;
};

} // namespace vdc

#endif // VDC_RESULT_H
