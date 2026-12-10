use fmm_rs::quanc8;

fn main() {
    // 1. Классический пример из книги Форсайта–Малькольма–Моулера:
    //    интеграл sin(x)/x на [0, 2]
    let sinc = |x: f64| if x == 0.0 { 1.0 } else { x.sin() / x };
    let r1 = quanc8(sinc, 0.0, 2.0, 0.0, 1e-10).expect("корректные параметры");
    println!("=== Интеграл sin(x)/x на [0, 2] ===");
    println!(
        "result = {:.15}, errest = {:.3e}, nofun = {}, flag = {}",
        r1.result, r1.errest, r1.nofun, r1.flag
    );

    // 2. Функция с острым пиком в нуле: 1 / (1 + 100 x^2) на [-1, 1]
    //    Точное значение = 0.2 * atan(10)
    let exact_peak = 0.2 * 10.0_f64.atan();
    let r2 = quanc8(|x| 1.0 / (1.0 + 100.0 * x * x), -1.0, 1.0, 1e-12, 1e-12)
        .expect("корректные параметры");
    println!("\n=== Интеграл 1 / (1 + 100 x^2) на [-1, 1] ===");
    println!(
        "result = {:.15}, exact = {:.15}, |err| = {:.3e}, nofun = {}, flag = {}",
        r2.result,
        exact_peak,
        (r2.result - exact_peak).abs(),
        r2.nofun,
        r2.flag
    );
}
