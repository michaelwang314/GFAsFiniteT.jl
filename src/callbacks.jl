struct Callback{FunctionType, InputType, OutputType}
    func::FunctionType
    input::InputType
    output::OutputType
    
    start::Int64
    period::Int64
end

function Callback(func, input, output, period::Int64; start::Int64 = 1)
    input = input isa Tuple ? input : (input,)

    return Callback(func, input, output, start, period)
end

