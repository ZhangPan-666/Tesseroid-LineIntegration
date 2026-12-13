#include "mex.h"

#include "_TLI_estimate.h"

#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <exception>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct MatrixView {
    const double* data;
    mwSize rows;

    double operator()(mwSize row, mwSize column) const {
        return data[row + rows * column];
    }
};

struct GatewayError : std::runtime_error {
    std::string id;
    GatewayError(const char* error_id, const std::string& message)
        : std::runtime_error(message), id(error_id) {}
};

void require(bool condition, const char* id, const std::string& message) {
    if (!condition) {
        throw GatewayError(id, message);
    }
}

MatrixView real_double_matrix(const mxArray* value, mwSize columns,
                              const char* argument_name) {
    require(mxIsDouble(value) && !mxIsComplex(value) && !mxIsSparse(value),
            "TesseroidLineIntegration:InvalidType",
            std::string(argument_name) + " must be a full, real double matrix.");
    require(mxGetNumberOfDimensions(value) == 2 && mxGetN(value) == columns,
            "TesseroidLineIntegration:InvalidSize",
            std::string(argument_name) + " must have exactly " +
                std::to_string(columns) + " columns.");
    return {mxGetPr(value), mxGetM(value)};
}

double nonnegative_scalar(const mxArray* value, const char* argument_name) {
    require(mxIsDouble(value) && !mxIsComplex(value) &&
                mxGetNumberOfElements(value) == 1,
            "TesseroidLineIntegration:InvalidTolerance",
            std::string(argument_name) + " must be a real double scalar.");
    const double result = mxGetScalar(value);
    require(std::isfinite(result) && result >= 0.0,
            "TesseroidLineIntegration:InvalidTolerance",
            std::string(argument_name) + " must be finite and nonnegative.");
    return result;
}

std::string text_scalar(const mxArray* value) {
    require(mxIsChar(value),
            "TesseroidLineIntegration:InvalidMode",
            "Mode and component must be character vectors.");
    char* raw = mxArrayToUTF8String(value);
    require(raw != nullptr,
            "TesseroidLineIntegration:InvalidMode",
            "Unable to read the requested calculation mode.");
    std::string result(raw);
    mxFree(raw);
    return result;
}

bool logical_scalar(const mxArray* value) {
    require((mxIsLogical(value) || mxIsDouble(value)) &&
                mxGetNumberOfElements(value) == 1,
            "TesseroidLineIntegration:InvalidParallelFlag",
            "The parallel flag must be a logical or numeric scalar.");
    return mxIsLogical(value) ? mxIsLogicalScalarTrue(value)
                              : mxGetScalar(value) != 0.0;
}

struct Diagnostics {
    std::atomic<std::size_t> nonconverged{0};
    std::string first_message;

    void inspect(const std::vector<Tesseroid::EstimateInfo>& result,
                 mwSize point_index, mwSize model_index, unsigned mask) {
        for (std::size_t k = 0; k < result.size(); ++k) {
            if (!(mask & (1u << k))) continue;
            const auto& item = result[k];
            if (!std::isfinite(item.value) || !std::isfinite(item.error)) {
                std::ostringstream message;
                message << "Non-finite result for point "
                        << static_cast<unsigned long long>(point_index + 1)
                        << ", tesseroid "
                        << static_cast<unsigned long long>(model_index + 1)
                        << ", component " << Tesseroid::component_name(item.component)
                        << ". Estimated error=" << item.error
                        << ", value=" << item.value << ".";
                throw std::runtime_error(message.str());
            }
            if (!item.converged && nonconverged.fetch_add(1, std::memory_order_relaxed) == 0) {
                std::ostringstream message;
                message << "Point "
                        << static_cast<unsigned long long>(point_index + 1)
                        << ", tesseroid "
                        << static_cast<unsigned long long>(model_index + 1)
                        << ", component " << Tesseroid::component_name(item.component)
                        << ": estimated error=" << item.error
                        << ", value=" << item.value << ".";
                first_message = message.str();
            }
        }
    }

    void warn_if_needed() const {
        const std::size_t count = nonconverged.load(std::memory_order_relaxed);
        if (count != 0) {
            mexWarnMsgIdAndTxt(
                "TesseroidLineIntegration:Nonconvergence",
                "%llu component evaluation(s) did not meet the requested "
                "tolerance and were returned with finite values. First: %s",
                static_cast<unsigned long long>(count), first_message.c_str());
        }
    }
};

template<std::size_t N>
void evaluate_points(const mxArray* parameters, const MatrixView& points,
                     const Tesseroid::EstimateOptions& options, bool parallel,
                     const std::string& component, int output_count, mxArray* output[]) {
    using namespace Tesseroid::work_detail;
    require(output_count > 0 && output_count <= static_cast<int>(N),
            "TesseroidLineIntegration:OutputCount", "Invalid number of outputs.");
    const Selection<N> selected(component.empty() ? (1u << output_count) - 1
                                                  : output_mask(component, N));
    require(selected.columns.size() == static_cast<std::size_t>(output_count),
            "TesseroidLineIntegration:OutputCount",
            "Request one output for a named component or three for 'vector'.");
    Model<N> model{};
    const auto input = real_double_matrix(parameters, model.size(), "TesseroidParameters");
    for (std::size_t i = 0; i < model.size(); ++i)
        model[i] = input.rows ? input.data + input.rows * i : nullptr;
    std::array<double*, N> target{};
    for (std::size_t i = 0; i < selected.columns.size(); ++i) {
        output[i] = mxCreateDoubleMatrix(points.rows, 1, mxREAL);
        target[selected.columns[i]] = mxGetPr(output[i]);
    }
    Diagnostics diagnostics;
    std::atomic<bool> failed{false};
    std::string error_message;

    auto evaluate_one = [&](mwSize point_index) {
        if (failed.load(std::memory_order_relaxed)) {
            return;
        }
        try {
            const Tesseroid::Point point{
                points(point_index, 0), points(point_index, 1), points(point_index, 2)};
            const auto value = coordinate(input.rows, model, point, options, selected,
                [&](const auto& result, std::size_t row) {
                    if constexpr (N == 20)
                        diagnostics.inspect(result, point_index, row, selected.derivatives);
                });
            for (auto k : selected.columns) {
                if (!std::isfinite(value[k]))
                    throw std::runtime_error("Non-finite result at point " + std::to_string(point_index + 1));
                target[k][point_index] = value[k];
            }
        } catch (const std::exception& error) {
            if (!failed.exchange(true)) {
                error_message = error.what();
            }
        } catch (...) {
            if (!failed.exchange(true)) {
                error_message = "Unknown C++ exception.";
            }
        }
    };

    if (parallel) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
        for (mwIndex point_index = 0;
             point_index < static_cast<mwIndex>(points.rows); ++point_index) {
            evaluate_one(static_cast<mwSize>(point_index));
        }
#else
        throw std::runtime_error(
            "This MEX file was built without OpenMP support. Rebuild it with "
            "build_Tesseroid_LineIntegration_mex.");
#endif
    } else {
        for (mwSize point_index = 0; point_index < points.rows; ++point_index) {
            evaluate_one(point_index);
            if (failed.load()) {
                break;
            }
        }
    }

    if (failed.load()) {
        throw std::runtime_error(error_message);
    }
    if constexpr (N == 20) diagnostics.warn_if_needed();
}

} // namespace

MEXFUNCTION_LINKAGE void mexFunction(int output_count, mxArray* output[],
                                     int input_count, const mxArray* input[]) {
    try {
        require(input_count == 6 || input_count == 7,
                "TesseroidLineIntegration:InputCount",
                "Expected mode, model, points, AT, RT, parallel flag and optional component.");
        const std::string mode = text_scalar(input[0]);
        const auto points = real_double_matrix(input[2], 3, "PointParameters");
        const auto options = Tesseroid::work_detail::options(
            nonnegative_scalar(input[3], "AT"), nonnegative_scalar(input[4], "RT"));
        const bool parallel = logical_scalar(input[5]);
        const std::string component = input_count == 7 ? text_scalar(input[6]) : "";
        if (mode == "gravity")
            evaluate_points<20>(input[1], points, options, parallel, component, output_count, output);
        else if (mode == "magnetic")
            evaluate_points<10>(input[1], points, options, parallel, component, output_count, output);
        else
            throw GatewayError("TesseroidLineIntegration:InvalidMode",
                               "Unknown mode '" + mode + "'. Use 'gravity' or 'magnetic'.");
    } catch (const GatewayError& error) {
        mexErrMsgIdAndTxt(error.id.c_str(), "%s", error.what());
    } catch (const std::exception& error) {
        mexErrMsgIdAndTxt("TesseroidLineIntegration:CalculationFailed",
                          "%s", error.what());
    } catch (...) {
        mexErrMsgIdAndTxt("TesseroidLineIntegration:CalculationFailed",
                          "Unknown native exception.");
    }
}
